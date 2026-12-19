"""All budgets where testing against binary64 changes a verdict.

One row per problem, metric and distinct input file. Counts over budget
values describe this exact finite dataset. They are not probabilities.
"""

import argparse
from collections import Counter
import csv
from itertools import groupby
import json
from pathlib import Path
import struct

from cases import OUT
from certificate import digest
from problems import SUITE, RATIOS
from reference import parse_mp, nearest
from ticks import OVERFLOW, ULP_TICKS
from validate import archives, declarations
from verify import csv_rows, require, save


def unique(out):
    data = archives(out)
    info = declarations(out)
    for problem in SUITE:
        intervals, _ = parse_mp(out / "extended-mp" / (problem + ".gz"))
        rounded = b"".join(struct.pack("<d", float(v)) for v in nearest(intervals))
        for mode in ("ulp", "absolute"):
            known = info.get(problem + "-" + mode)
            if known:
                require(
                    digest(rounded) == known["example"],
                    problem + " reference does not match the proof",
                )
    files = {}
    with (out / "extended_runs.csv").open() as stream:
        for record in csv.DictReader(stream):
            mode = record["mode"]
            if mode == "fixed":
                continue
            problem = record["problem"]
            solver = record["solver"]
            blob = data[problem][solver]
            key = (mode, problem, blob)
            minimum = info[problem + "-" + mode]["minimum"]
            exact = int(record["result"])
            rounded = min(OVERFLOW, int(record["rounded_reference"]))
            require(
                abs(exact - rounded) <= minimum and exact >= minimum,
                "impossible reference error",
            )
            if key in files:
                row = files[key]
                require(
                    (exact, rounded) == (row["exact"], row["rounded"]),
                    "duplicate trace, inconsistent scores",
                )
                row["multiplicity"] += 1
                continue
            lo, hi = sorted([exact, rounded])
            files[key] = {
                "mode": mode,
                "problem": problem,
                "sha256": digest(blob),
                "example_solver": solver,
                "multiplicity": 1,
                "minimum": minimum,
                "exact": exact,
                "rounded": rounded,
                "witness": int(record["index"]),
                "verdict": (
                    "false_pass"
                    if rounded < exact
                    else "false_fail"
                    if rounded > exact
                    else "agree"
                ),
                "first_budget": lo if lo < hi else None,
                "last_budget": hi - 1 if lo < hi else None,
            }
    return sorted(
        files.values(), key=lambda r: (r["mode"], r["problem"], r["exact"], r["sha256"])
    )


def partition(mode, rows):
    # Both verdicts are monotone in the budget. The set of passing files
    # changes only at an observed score. Include the two end segments.
    events = sorted({0, OVERFLOW} | {r[k] for r in rows for k in ("exact", "rounded")})
    data = []
    for lo, hi in zip(events, events[1:]):
        both = sum(max(r["exact"], r["rounded"]) <= lo for r in rows)
        passed = sum(r["exact"] <= lo for r in rows)
        proxy = sum(r["rounded"] <= lo for r in rows)
        data.append(
            {
                "mode": mode,
                "first_budget": lo,
                "last_budget": hi - 1,
                "pass": passed,
                "proxy_pass": proxy,
                "false_pass": proxy - both,
                "false_fail": passed - both,
            }
        )
    require(
        sum(d["last_budget"] - d["first_budget"] + 1 for d in data) == OVERFLOW,
        "incomplete partition",
    )
    return data


def summarize(rows, blocks):
    widths = [
        r["last_budget"] - r["first_budget"] + 1
        for r in blocks
        if r["false_pass"] + r["false_fail"]
    ]
    report = {
        "files": len(rows),
        "runs": sum(r["multiplicity"] for r in rows),
        "optimal": sum(r["minimum"] == r["exact"] for r in rows),
        "optimal_nonidentical": sum(
            r["minimum"] == r["exact"] and r["rounded"] > 0 for r in rows
        ),
        "saturated": sum(r["exact"] == OVERFLOW for r in rows),
        "budgets_with_disagreement": sum(widths),
        "peak_false_pass": max(b["false_pass"] for b in blocks),
        "peak_false_fail": max(b["false_fail"] for b in blocks),
        "max_difference": max(abs(r["exact"] - r["rounded"]) for r in rows),
        "intervals": dict(Counter(r["verdict"] for r in rows)),
        "within_factor_of_minimum": {
            str(k): sum(r["exact"] <= k * r["minimum"] for r in rows)
            for k in (1, 2, 4, 10, 100, 1000, 1000000)
        },
    }
    return report


def local_sweep(rows):
    results = []
    for j in RATIOS:
        k = int(ULP_TICKS * 2**j)
        for group in ("distinct", "all"):

            def count(condition):
                return sum(
                    (1 if group == "distinct" else r["multiplicity"])
                    for r in rows
                    if condition(r)
                )

            results.append(
                {
                    "log2_ulp": j,
                    "group": group,
                    "ticks": k,
                    "pass": count(lambda r: r["exact"] <= k),
                    "false_pass": count(lambda r: r["rounded"] <= k < r["exact"]),
                    "false_fail": count(lambda r: r["exact"] <= k < r["rounded"]),
                    "pass_possible": count(lambda r: r["minimum"] <= k),
                }
            )
    return results


def compute(out):
    rows = unique(out)
    stats = {}
    segments = []
    for mode, group in groupby(rows, lambda r: r["mode"]):
        values = list(group)
        blocks = partition(mode, values)
        stats[mode] = summarize(values, blocks)
        segments += blocks
    return {
        "ranges.csv": csv_rows(rows),
        "partitions.csv": csv_rows(segments),
        "ulp_sweep.csv": csv_rows(local_sweep([r for r in rows if r["mode"] == "ulp"])),
        "disagreement.json": json.dumps(stats, indent=2) + "\n",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    save(args.out, compute(args.out), args.write)
