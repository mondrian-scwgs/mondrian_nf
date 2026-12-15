#!/usr/bin/env python3
"""Write the two plate readings (step 2 of bulk alignment).

The reference share comes from BWA on the per-well sample (SAM on stdin),
weighted by the reads of each well's good lanes. The contaminant share comes
from the Kraken2 report: only genera outside Chordata (taxid 7711) count, so
the rule holds for any species.
"""

from __future__ import annotations

import argparse
import sys
from typing import TextIO

CHORDATA = "7711"
MIN_AS = 30


def read_sam(sam: TextIO) -> tuple[dict[str, int], dict[str, int]]:
    """Count primary records and well-mapped primary records per well (CB:Z tag)."""
    total: dict[str, int] = {}
    mapped: dict[str, int] = {}
    for line in sam:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 0x900:
            continue
        cb, score = "", -1
        for tag in f[11:]:
            if tag.startswith("CB:Z:"):
                cb = tag[5:]
            elif tag.startswith("AS:i:"):
                score = int(tag[5:])
        total[cb] = total.get(cb, 0) + 1
        mapped[cb] = mapped.get(cb, 0) + (not flag & 4 and score >= MIN_AS)
    return total, mapped


def read_weights(lane_check: TextIO) -> dict[str, int]:
    """Sum reads_r1 + reads_r2 over the ok lanes of each well."""
    weight: dict[str, int] = {}
    next(lane_check)  # header
    for line in lane_check:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 5 and f[2] == "ok":
            weight[f[0]] = weight.get(f[0], 0) + int(f[3]) + int(f[4])
    return weight


def reference_share(
    total: dict[str, int], mapped: dict[str, int], weight: dict[str, int]
) -> float:
    """Return 100 * weighted mean of mapped/total over wells in both tables."""
    wells = [w for w in total if w in weight]
    den = sum(weight[w] for w in wells)
    if den == 0:
        raise SystemExit("no well of the sample has an ok lane in the lane check table")
    return 100 * sum(weight[w] * mapped[w] / total[w] for w in wells) / den


def outside_chordata_genera(report: TextIO) -> list[tuple[str, int]]:
    """Return (genus, clade reads) for rank-G rows not under Chordata, in report order."""
    genera: list[tuple[str, int]] = []
    chordata_depth = -1  # depth of the Chordata row while inside its subtree
    for line in report:
        f = line.rstrip("\n").split("\t")
        if len(f) < 6:
            continue
        name = f[5]
        depth = (len(name) - len(name.lstrip(" "))) // 2
        if chordata_depth >= 0 and depth <= chordata_depth:
            chordata_depth = -1
        if f[4].strip() == CHORDATA:
            chordata_depth = depth
        if f[3].strip() == "G" and chordata_depth < 0:
            genera.append((name.strip(), int(f[1])))
    return genera


def readings(
    sam: TextIO, lane_check: TextIO, report: TextIO, reference_name: str
) -> list[tuple[str, str, str]]:
    """Return the rows of plate_readings.tsv."""
    total, mapped = read_sam(sam)
    records = sum(total.values())
    if records == 0:
        raise SystemExit("the SAM input has 0 primary records")
    pairs = records // 2
    genera = outside_chordata_genera(report)
    rows = [
        ("sample_pairs", "", str(pairs)),
        (
            "reference_share_pct",
            reference_name,
            f"{reference_share(total, mapped, read_weights(lane_check)):.2f}",
        ),
        (
            "contaminant_share_pct",
            "outside Chordata",
            f"{100 * sum(n for _, n in genera) / pairs:.2f}",
        ),
    ]
    top = sorted(genera, key=lambda g: (-g[1], g[0]))[:3]  # ties by name
    rows += [
        (f"top_genus_{i}", g, f"{100 * n / pairs:.2f}")
        for i, (g, n) in enumerate(top, 1)
    ]
    return rows


def selftest() -> None:
    """Check both readings on a tiny SAM and Kraken2 report."""
    import io

    def rec(cb: str, flag: int, score: int) -> str:
        a = f"\tAS:i:{score}" if score >= 0 else ""
        return f"r\t{flag}\tchr1\t1\t60\t10M\t=\t1\t0\tA\tI{a}\tCB:Z:{cb}\n"

    sam = "@HD\tVN:1.6\n" + "".join(
        [
            rec("A", 0x41, 40),
            rec("A", 0x81, 25),  # one of two passes
            rec("A", 0x41 | 0x100, 60),  # secondary: ignored
            rec("B", 0x41, 50),
            rec("B", 0x81, 50),
            rec("B", 0x45, -1),
            rec("B", 0x89, 35),
            rec("C", 0x41, 50),
            rec("C", 0x81, 50),  # well with no ok lane
        ]
    )
    lanes = (
        "cell_id\treadgroup_id\tstatus\treads_r1\treads_r2\treason\n"
        "A\tL1\tok\t50\t50\t\nA\tL2\tok\t50\t50\t\nB\tL1\tok\t300\t300\t\n"
        "C\tL1\tbad\t5\t0\t0 reads\n"
    )
    report = (
        "\n".join(
            "\t".join(r)
            for r in [
                ("10.0", "1", "1", "U", "0", "unclassified"),
                ("90.0", "9", "0", "R", "1", "root"),
                ("10.0", "1", "1", "G", "999", "  Abovia"),  # above Chordata: counts
                ("50.0", "5", "0", "P", "7711", "  Chordata"),
                (
                    "50.0",
                    "5",
                    "0",
                    "G",
                    "9605",
                    "    Homo",
                ),  # under Chordata: must not count
                ("50.0", "5", "5", "S", "9606", "      Homo sapiens"),
                ("30.0", "3", "0", "P", "1224", "  Proteobacteria"),
                ("30.0", "3", "0", "G", "13687", "    Sphingomonas"),
                ("20.0", "2", "2", "G1", "1", "      not a genus row"),
            ]
        )
        + "\n"
    )
    rows = readings(io.StringIO(sam), io.StringIO(lanes), io.StringIO(report), "GRCh37")
    # A: 1/2 mapped, weight 200; B: 3/4 mapped, weight 600 -> (100 + 450) / 800
    assert rows[0] == ("sample_pairs", "", "4"), rows[0]
    assert rows[1] == ("reference_share_pct", "GRCh37", "68.75"), rows[1]
    assert rows[2] == ("contaminant_share_pct", "outside Chordata", "100.00"), rows[2]
    assert rows[3:] == [
        ("top_genus_1", "Sphingomonas", "75.00"),
        ("top_genus_2", "Abovia", "25.00"),
    ], rows[3:]
    print("selftest passed")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--lane-check", help="lane_check.tsv with header, all lanes of the plate"
    )
    p.add_argument("--kraken-report", help="Kraken2 report of the plate sample")
    p.add_argument("--reference-name", default="reference")
    p.add_argument("--output", default="plate_readings.tsv")
    p.add_argument("--selftest", action="store_true")
    a = p.parse_args()
    if a.selftest:
        selftest()
        return
    if not a.lane_check or not a.kraken_report:
        p.error("--lane-check and --kraken-report are required")
    with open(a.lane_check) as lanes, open(a.kraken_report) as report:
        rows = readings(sys.stdin, lanes, report, a.reference_name)
    with open(a.output, "w") as out:
        out.write("reading\tname\tvalue\n")
        out.writelines("\t".join(r) + "\n" for r in rows)


if __name__ == "__main__":
    main()
