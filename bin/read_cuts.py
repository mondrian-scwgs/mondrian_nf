#!/usr/bin/env python3
"""Read each well's fixed read start and adapter from FastQC, for fastp.

This is the one place that holds the cut and adapter rule (step 3 of bulk alignment).
A small well with no clear read start takes the cut of the plate.
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import Counter
from pathlib import Path
from typing import NamedTuple

MIN_SHARE = 70.0  # a position is fixed when one base holds this share or more
MIN_CUT = 10  # a shorter fixed run is not a cut
# fastp 0.23.4 exits 255 on --trim_front1/--trim_front2 above 30, so a longer
# fixed run (an almost empty or adapter-dimer well) counts as no clear start.
MAX_CUT = 30
MIN_ADAPTER = 0.1  # FastQC adapter share at the last position to name an adapter
COLUMNS = [
    "well",
    "L1",
    "S1",
    "L2",
    "S2",
    "A1",
    "A2",
    "ad1name",
    "ad1pct",
    "ad2name",
    "ad2pct",
    "from1",
    "from2",
]
SUFFIXES = {"_R1_fastqc_data.txt": 0, "_R2_fastqc_data.txt": 1}


class End(NamedTuple):
    """What FastQC says about one read end of one well."""

    total: int
    cut_len: int
    cut_seq: str
    ad_name: str
    ad_pct: str
    ad_seq: str


NO_END = End(0, 0, "", "", "", "")


def num(text: str) -> float:
    """Convert a FastQC field like awk's ``$i+0``: bad or missing gives 0."""
    try:
        value = float(text.split("-")[0])
    except ValueError:
        return 0.0
    return value if math.isfinite(value) else 0.0


def read_adapters(text: str) -> dict[str, str]:
    """Map adapter name to sequence from FastQC's ``adapter_list.txt``."""
    adapters = {}
    for line in text.splitlines():
        fields = [f for f in line.split("\t") if f]
        if not line.startswith("#") and len(fields) >= 2:
            adapters[fields[0]] = fields[1]
    return adapters


def read_end(text: str, adapters: dict[str, str]) -> End:
    """Find the fixed read start and the adapter in one ``fastqc_data.txt``."""
    module = ""
    total = 0
    bases: list[str] = []
    cut_len, cut_seq, stopped = 0, "", False
    ad_header: list[str] = []
    ad_last = ""
    for line in text.splitlines():
        fields = line.split("\t")
        if line.startswith(">>"):
            module = "" if line.startswith(">>END_MODULE") else fields[0]
        elif module == ">>Basic Statistics" and fields[0] == "Total Sequences":
            total = int(num(fields[1])) if len(fields) > 1 else 0
        elif module == ">>Per base sequence content":
            if line.startswith("#"):
                bases = fields[1:5]
            elif not stopped:
                shares = [num(f) for f in (fields[1:5] + [""] * 4)[:4]]
                best = max(shares)
                # First base wins a tie.
                base = bases[shares.index(best)] if len(bases) == 4 else ""
                if num(fields[0]) == cut_len + 1 and best >= MIN_SHARE:
                    cut_len += 1
                    cut_seq += base
                else:
                    stopped = True
        elif module == ">>Adapter Content":
            if line.startswith("#"):
                ad_header = fields
            else:
                ad_last = line
    if cut_len < MIN_CUT or cut_len > MAX_CUT:
        cut_len, cut_seq = 0, ""
    if not ad_last:
        return End(total, cut_len, cut_seq, "", "", "")
    best_pct, best_name = -1.0, ""
    for i, field in enumerate(ad_last.split("\t")[1:], start=1):
        name = ad_header[i] if i < len(ad_header) else ""
        if name not in ("PolyA", "PolyG") and num(field) > best_pct:
            best_pct, best_name = num(field), name
    ad_seq = adapters.get(best_name, "") if best_pct >= MIN_ADAPTER else ""
    return End(total, cut_len, cut_seq, best_name, f"{best_pct:.6g}", ad_seq)


def revcomp(seq: str) -> str:
    """Return the reverse complement of an ACGT sequence."""
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def plate_cut(cuts: list[tuple[int, str]]) -> tuple[int, str]:
    """Return the cut that more than half of the plate's wells have, or no cut."""
    counts = Counter(c for c in cuts if c[0] > 0)
    if counts:
        cut, n = counts.most_common(1)[0]
        if 2 * n > len(cuts):
            return cut
    return (0, "")


def cut_rows(wells: dict[str, list[End]], sample_reads: int) -> list[dict[str, str]]:
    """Give each well its cuts, plate fallback and adapters, in name order."""
    names = sorted(wells)
    final: dict[str, list[tuple[int, str, str]]] = {w: [] for w in names}
    for k in (0, 1):
        plate = plate_cut([(wells[w][k].cut_len, wells[w][k].cut_seq) for w in names])
        for w in names:
            end = wells[w][k]
            if end.cut_len > 0:
                final[w].append((end.cut_len, end.cut_seq, "well"))
            elif end.total < sample_reads and plate[0] > 0:
                # A small well's FastQC sample was not full, so its own
                # reading is weak; the plate's cut is the better guess.
                final[w].append((plate[0], plate[1], "plate"))
            else:
                final[w].append((0, "", "none"))
    rows = []
    for w in names:
        (l1, s1, f1), (l2, s2, f2) = final[w]
        e1, e2 = wells[w]
        # The fixed start of one read shows up as adapter at the end of the other.
        a1 = revcomp(s2) if l2 > 0 else e1.ad_seq
        a2 = revcomp(s1) if l1 > 0 else e2.ad_seq
        rows.append(
            dict(
                zip(
                    COLUMNS,
                    [
                        w,
                        str(l1),
                        s1,
                        str(l2),
                        s2,
                        a1,
                        a2,
                        e1.ad_name,
                        e1.ad_pct,
                        e2.ad_name,
                        e2.ad_pct,
                        f1,
                        f2,
                    ],
                )
            )
        )
    return rows


def fake_fastqc(
    total: int, first: str, adapter_pct: float = 0.0, content: bool = True
) -> str:
    """Build a small ``fastqc_data.txt`` whose first bases are fixed as given."""
    lines = [">>Basic Statistics\tpass", f"Total Sequences\t{total}", ">>END_MODULE"]
    if content:
        lines += [">>Per base sequence content\tfail", "#Base\tG\tA\tT\tC"]
        for pos in range(1, 41):
            base = first[pos - 1] if pos <= len(first) else ""
            lines.append(
                "\t".join([str(pos)] + [("90" if b == base else "3") for b in "GATC"])
            )
        lines.append(">>END_MODULE")
    lines += [
        ">>Adapter Content\tpass",
        "#Position\tIllumina Universal Adapter\tNextera Transposase Sequence\tPolyA\tPolyG",
        "1\t0.0\t0.0\t0.0\t0.0",
        f"40\t0.01\t{adapter_pct}\t0.0\t50.0",
        ">>END_MODULE",
    ]
    return "\n".join(lines) + "\n"


def selftest() -> None:
    """Check the rule on made-up FastQC files."""
    adapters = read_adapters(
        "# c\nIllumina Universal Adapter\t\tAGATCGGAAGAG\n"
        "Nextera Transposase Sequence\t\t\tCTGTCTCTTATA\n"
    )
    cut = "CAATTAACTAGATGTGTATAAGAGACAG"
    assert read_end(fake_fastqc(100000, cut), adapters)[1:3] == (28, cut)
    assert read_end(fake_fastqc(100000, "ACGTACGTA"), adapters)[1:3] == (0, "")
    no_module = read_end(fake_fastqc(100000, cut, 5.0, content=False), adapters)
    assert no_module[1:3] == (0, "") and no_module.ad_seq == "CTGTCTCTTATA"
    assert read_end("", adapters) == NO_END
    plain = read_end(fake_fastqc(100000, "", 5.0), adapters)
    wells = {
        "a": [plain, read_end(fake_fastqc(100000, cut), adapters)],
        "b": [plain, read_end(fake_fastqc(100000, cut), adapters)],
        "c": [plain, read_end(fake_fastqc(100000, cut), adapters)],
        "small": [plain, read_end(fake_fastqc(21685, "AC"), adapters)],
        "large": [plain, read_end(fake_fastqc(100000, "AC"), adapters)],
    }
    rows = {r["well"]: r for r in cut_rows(wells, 100000)}
    assert rows["small"]["L2"] == "28" and rows["small"]["from2"] == "plate"
    assert rows["small"]["A1"] == "CTGTCTCTTATACACATCTAGTTAATTG"
    assert rows["small"]["A2"] == "" and rows["small"]["from1"] == "none"
    assert rows["large"]["L2"] == "0" and rows["large"]["from2"] == "none"
    assert rows["large"]["A1"] == "CTGTCTCTTATA"
    assert rows["a"]["from2"] == "well"
    # An almost empty well is fixed at every position; it gets the plate's cut.
    tiny = read_end(fake_fastqc(1, cut + "ACGTACGTACGT"), adapters)
    wells["small"] = [plain, tiny]
    rows = {r["well"]: r for r in cut_rows(wells, 100000)}
    assert rows["small"]["L2"] == "28" and rows["small"]["from2"] == "plate"
    print("selftest passed")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "fastqc_data",
        nargs="*",
        type=Path,
        help="<well>_R1_fastqc_data.txt and <well>_R2_fastqc_data.txt files of one plate",
    )
    parser.add_argument("--adapter-list", type=Path, help="FastQC's adapter_list.txt")
    parser.add_argument(
        "--sample-reads",
        type=int,
        default=100000,
        help="reads per end given to FastQC; a well with fewer is small",
    )
    parser.add_argument("--out", type=Path, default=Path("cuts.tsv"))
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    if args.adapter_list is None:
        parser.error("--adapter-list is required")
    adapters = read_adapters(args.adapter_list.read_text())
    wells: dict[str, list[End]] = {}
    for path in args.fastqc_data:
        suffix = next((s for s in SUFFIXES if path.name.endswith(s)), None)
        if suffix is None:
            sys.exit(
                f"read_cuts.py: {path.name} does not end in _R1_fastqc_data.txt or "
                "_R2_fastqc_data.txt; rename it so the well name can be read"
            )
        well = path.name[: -len(suffix)]
        wells.setdefault(well, [NO_END, NO_END])[SUFFIXES[suffix]] = read_end(
            path.read_text(), adapters
        )
    with args.out.open("w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for row in cut_rows(wells, args.sample_reads):
            out.write("\t".join(row[c] for c in COLUMNS) + "\n")


if __name__ == "__main__":
    main()
