"""Reconstruct the archived choices and compare independent reference methods.

This is a numerical reproducibility check. To check the mathematics run
recheck.py, which regenerates the source and invokes the AnTT kernels.
"""

import argparse
import csv
from fractions import Fraction as Q
import io
import json
import math
from pathlib import Path
import struct
from statistics import median

from cases import OUT, NAMES, SCALE, benchmarks, traces, project, select
from certificate import digest, render
from model import propose, value
from ode_oracle import portable
from reference import double_data, errors, first, intervals, mp_data, nearest
from run import cases


def require(test, message):
    if not test:
        raise ValueError(message)


def table_for(p, proposal, name, measured):
    table = proposal.pack()
    proof = render(p, proposal, table, 144).encode()
    require(
        digest(proof) == measured["proof"] and len(proof) == measured["proof_bytes"],
        name + " theorem changed",
    )
    require(
        digest(table) == measured["table"] and len(table) == measured["table_bytes"],
        name + " table changed",
    )
    require(
        str(proposal.rows[-1][1]) == measured["radius"], name + " end bound changed"
    )
    return table


def inspect_bounds(name, p, proposal, mp, double):
    # Check every cut against the independent, archived CAPD-MP intervals.
    # This proves agreement of both baselines for arbitrary finite inputs,
    # subject to CAPD-MP enclosing the same exact solution.
    knots = [(p.initial, Q(0))] + [(x, r) for x, r, _ in proposal.rows]
    box = [(x[i] - r, x[i] + r) for x, r in knots for i in p.observe]
    target = p.atol
    require(p.rtol == 0, "comparison requires absolute thresholds")
    for (lo, hi), (low, high), (a, b), (c, d) in zip(
        proposal.windows, mp, box, double, strict=True
    ):
        require(lo <= hi, name + " was intended to be feasible")
        require(max(a, c, low) <= min(b, d, high), name + " enclosures are disjoint")
        require(
            Q(value(lo - 1)) < low - target <= high - target <= Q(value(lo)),
            name + " lower cut not reproduced",
        )
        require(
            Q(value(hi)) <= low + target <= high + target < Q(value(hi + 1)),
            name + " upper cut not reproduced",
        )
    return box


def comparison(a, b):
    if a == b:
        return "agree"
    if a is None:
        return "false_fail"
    if b is None:
        return "false_pass"
    return "different_first"


def analyse(name, label, p, raw, values, mp, double, rounded, windows, results):
    table = windows.pack()
    dim = len(p.observe)
    rows = []
    for solver, samples in values.items():
        status, i = portable(table, raw[solver])
        require(
            [status, i] == results[solver] and status in (0, 1),
            f"{name} {label} {solver} native disagreement",
        )
        true = i if status else None
        r = first(samples, rounded, p.atol)
        s = first(samples, values["scipy-DOP853-13"], p.atol)
        f, d, unknown = intervals(samples, double, p.atol)
        require(
            f is None or (true is not None and f >= true), "CAPD disagrees on failure"
        )
        require(
            true is None or f == true or (d is not None and d <= true),
            "CAPD disagrees on success",
        )
        focus = 2 if name == "duffing" else dim
        projected = next(
            (
                k
                for k, (lo, hi) in enumerate(windows.windows)
                if k % dim < focus and not value(lo) <= samples[k] <= value(hi)
            ),
            None,
        )
        projected_ref = first(samples, rounded, p.atol, dim, focus)
        rows.append(
            {
                "problem": name,
                "threshold": label,
                "solver": solver,
                "failure": true,
                "capd_failure": f,
                "capd_first_unknown": d,
                "capd_unknown_count": unknown,
                "rounded_failure": r,
                "rounded_result": comparison(true, r),
                "dop853_failure": s,
                "dop853_result": comparison(true, s),
                "physical_failure": projected,
                "rounded_physical_failure": projected_ref,
            }
        )
    summary = {
        "pass": sum(r["failure"] is None for r in rows),
        "fail": sum(r["failure"] is not None for r in rows),
        "capd_pass": sum(
            r["capd_failure"] is None and r["capd_first_unknown"] is None for r in rows
        ),
        "capd_fail": sum(r["capd_failure"] is not None for r in rows),
        "capd_unknown": sum(
            r["capd_failure"] is None and r["capd_first_unknown"] is not None
            for r in rows
        ),
        "capd_unknown_scalars": sum(r["capd_unknown_count"] for r in rows),
        "capd_unknown_prefixes": sum(
            r["capd_first_unknown"] is not None
            and (
                r["capd_failure"] is None or r["capd_first_unknown"] < r["capd_failure"]
            )
            for r in rows
        ),
        "physical_false_pass": sum(
            r["physical_failure"] is not None and r["rounded_physical_failure"] is None
            for r in rows
        ),
    }
    for source in ("rounded", "dop853"):
        for outcome in ("false_pass", "false_fail", "different_first"):
            summary[source + "_" + outcome] = sum(
                r[source + "_result"] == outcome for r in rows
            )
    # Calculate the discrepancy at the first missed scalar from unrounded
    # MP endpoints, so the ratio can be reproduced without our guide.
    misses = {}
    for row in rows:
        if row["rounded_result"] != "false_pass":
            continue
        i = row["failure"]
        solver = row["solver"]
        x = values[solver][i]
        low, high = mp[i]
        lower, upper = max(low - x, x - high), max(high - x, x - low)
        require(lower > p.atol, "CAPD-MP did not confirm the failure")
        j, k = divmod(i, dim)
        misses[solver] = {
            "step": j,
            "axis": p.variables[p.observe[k]],
            "value": float(x),
            "rounded": float(rounded[i]),
            "lo_ratio": str(lower / p.atol),
            "hi_ratio": str(upper / p.atol),
        }
    if misses:
        summary["missed"] = misses
    return rows, summary


def median_time(series, n=3):
    require(len(series) == n and min(series) > 0, "incomplete timing data")
    return median(series)


def compute(out=OUT):
    archive = traces(out)
    reported = json.loads((out / "timings.json").read_text())["benchmarks"]
    summaries = {}
    comparisons = []
    data = {}
    for name, label, p in benchmarks():
        if label != "standard":
            continue
        mp, mt = mp_data(name, out)
        double, bits = double_data(name, p)
        require(
            b"".join(struct.pack("<Q", b) for b in bits) == archive[name]["rattle-rk4"],
            name + " Rattle archive changed",
        )
        maximum = max(max(abs(low), abs(high)) for low, high in mp)
        require(
            Q(math.ulp(float(maximum))) / 2 == Q(1, 2 ** SCALE[name]), "wrong scale"
        )
        data[name] = (archive[name], errors(archive[name]), mp, double, nearest(mp))
        summaries[name] = {
            "mp_ns": mt,
            "mp_max_width": float(max(h - low for low, h in mp)),
            "double_max_width": float(max(h - low for low, h in double)),
        }
    proposals = {}
    for name, label, p in cases():
        key = name + "-" + label
        print("Checking", key, flush=True)
        measured = reported[key]
        proposal = propose(p, 12, 144)
        table_for(p, proposal, key, measured)
        bad = [i for i, (low, h) in enumerate(proposal.windows) if low > h]
        stats = {
            "cells": len(proposal.windows),
            "empty": len(bad),
            "first_empty": bad[0] if bad else None,
            "generate_ns": median_time(measured["generate_ns"]),
            "verify_ns": median_time(measured["verify_ns"]),
            "proof_bytes": measured["proof_bytes"],
            "table_bytes": measured["table_bytes"],
        }
        if name in NAMES:
            raw, _, mp, double, rounded = data[name]
            group = {solver: project(p, row) for solver, row in raw.items()}
            mp, double, rounded = (select(p, x) for x in (mp, double, rounded))
            inspect_bounds(name, p, proposal, mp, double)
            if name in proposals:
                require(
                    proposals[name] == proposal.rows,
                    "guide depends on the accuracy target",
                )
            else:
                proposals[name] = proposal.rows
            rows, aggregate = analyse(
                name,
                label,
                p,
                group,
                errors(group),
                mp,
                double,
                rounded,
                proposal,
                measured["outputs"],
            )
            comparisons += rows
            stats.update(aggregate)
            for k in ("full", "early"):
                t = measured[k]
                stats[k + "_ns"] = median_time(t["ns"], 9) / t["runs"]
        summaries[key] = stats
    require(len(comparisons) == 670, "missing decisions")
    output = io.StringIO()
    writer = csv.DictWriter(
        output, fieldnames=list(comparisons[0]), lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(comparisons)
    return {
        "summary.json": json.dumps(summaries, indent=2) + "\n",
        "decisions.csv": output.getvalue(),
    }


def save(out, files, write):
    for name, contents in files.items():
        if write:
            (out / name).write_text(contents)
        else:
            require(
                (out / name).read_text() == contents,
                name + " differs from recomputation",
            )
        print(name, "written" if write else "agrees")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    save(args.out, compute(args.out), args.write)
