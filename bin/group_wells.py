#!/usr/bin/env python3
"""Group whole wells, in name order, up to a read limit per group (step 4 of bulk alignment).

Duplicate marking runs per group, so a group must hold whole wells. A well
larger than the limit is a group of its own.
"""
import argparse
import csv
from typing import Dict, Iterable, List, Tuple


def well_reads(rows: Iterable[Dict[str, str]]) -> Dict[str, int]:
    """Sum reads_r1 + reads_r2 over the ok lanes of each well; wells without one are left out."""
    totals: Dict[str, int] = {}
    for row in rows:
        if row["status"] == "ok":
            reads = int(row["reads_r1"]) + int(row["reads_r2"])
            totals[row["cell_id"]] = totals.get(row["cell_id"], 0) + reads
    return totals


def group(totals: Dict[str, int], limit: int) -> List[Tuple[str, int, int]]:
    """Return (well, reads, group) in byte order of the well name.

    A new group starts when the current one is not empty and the next well
    would take it over the limit.
    """
    out: List[Tuple[str, int, int]] = []
    g, cur = 0, 0
    for well in sorted(totals, key=lambda w: w.encode()):
        reads = totals[well]
        if cur > 0 and cur + reads > limit:
            g, cur = g + 1, 0
        cur += reads
        out.append((well, reads, g))
    return out


def write(rows: List[Tuple[str, int, int]], path: str) -> None:
    sums: Dict[int, int] = {}
    for _, reads, g in rows:
        sums[g] = sums.get(g, 0) + reads
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["well", "reads", "group", "group_reads"])
        for well, reads, g in rows:
            w.writerow([well, reads, f"{g:04d}", sums[g]])


def selftest() -> None:
    m = 1_000_000
    lanes = [  # given out of order on purpose
        {"cell_id": "e", "status": "ok", "reads_r1": str(m // 2), "reads_r2": str(m // 2)},
        {"cell_id": "a", "status": "ok", "reads_r1": str(2 * m), "reads_r2": str(2 * m)},
        {"cell_id": "c", "status": "ok", "reads_r1": str(2 * m), "reads_r2": str(2 * m)},
        {"cell_id": "b", "status": "ok", "reads_r1": str(2 * m), "reads_r2": str(2 * m)},
        {"cell_id": "d", "status": "ok", "reads_r1": str(6 * m), "reads_r2": str(6 * m)},
        {"cell_id": "b", "status": "bad", "reads_r1": str(9 * m), "reads_r2": "0"},
        {"cell_id": "z", "status": "bad", "reads_r1": "5", "reads_r2": "5"},
    ]
    rows = group(well_reads(lanes), 10 * m)
    assert [r[0] for r in rows] == ["a", "b", "c", "d", "e"], rows
    assert [r[2] for r in rows] == [0, 0, 1, 2, 3], rows
    assert rows[1][1] == 4 * m, "bad lane of b must be left out"
    assert [r[0] for r in group({"a_B": 1, "a_a": 1, "B": 1}, 10)] == ["B", "a_B", "a_a"]
    print("selftest ok")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lane-check", help="lane_check.tsv with header")
    p.add_argument("--reads-per-group", type=int, default=10_000_000)
    p.add_argument("--out", default="groups.tsv")
    p.add_argument("--selftest", action="store_true")
    a = p.parse_args()
    if a.selftest:
        selftest()
        return
    if not a.lane_check:
        p.error("--lane-check is required")
    with open(a.lane_check, newline="") as fh:
        totals = well_reads(csv.DictReader(fh, delimiter="\t"))
    if not totals:
        raise SystemExit(f"{a.lane_check}: no well has an ok lane; nothing to align")
    write(group(totals, a.reads_per_group), a.out)


if __name__ == "__main__":
    main()
