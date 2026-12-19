"""Reconstruct the archived choices and compare independent reference methods.

This is a numerical reproducibility check. To check the mathematics run
recheck.py, which regenerates the source and invokes the AnTT kernels.
"""

import argparse
import csv
from fractions import Fraction as Q
import io
from itertools import combinations
import json
import math
from pathlib import Path
import struct
from statistics import median

from cases import OUT, NAMES, SCALE, benchmarks, traces, project, select
from ode_oracle import encoding
from certificate import digest, render
from model import propose, value
from ticks import (
    BIAS,
    OVERFLOW,
    SCALE as TICKS,
    optimum,
    portable_score,
    split,
    ULP_TICKS,
)
from ode_oracle import portable
from reference import double_data, errors, first, intervals, mp_data, nearest
from run import cases
from problems import RATIOS


def require(test, message):
    if not test:
        raise ValueError(message)


def table_for(p, proposal, name, measured, meter=False):
    table = proposal.pack()
    proof = render(p, proposal, table, 144, meter).encode()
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


def score_bounds(x, intervals, units):
    """Enclose every ceiled scalar error using exact rational endpoints."""
    lows = []
    highs = []
    for v, (lo, hi), unit in zip(x, intervals, units, strict=True):
        lows.append(math.ceil(max(0, lo - v, v - hi) / unit))
        highs.append(math.ceil(max(v - lo, hi - v) / unit))
    return lows, highs


def spacing(y):
    # The binade is determined from the MPFR endpoints separately
    # from the proposed levels in the generated oracle.
    if y == 0:
        return Q(2) ** -1074
    _, e = math.frexp(float(y))
    if not Q(2) ** (e - 1) <= abs(y) < Q(2) ** e:
        raise ValueError("the rounded value crosses a binade boundary")
    return Q(2) ** max(-1074, e - 53)


def validate_table(mp, table, ulp):
    units = []
    for (lo, hi), (a, b) in zip(mp, struct.iter_unpack("<QQ", table), strict=True):
        total, step = split(a, b)
        for endpoint in lo, hi:
            expected = spacing(endpoint) / ULP_TICKS if ulp else Q(1, TICKS)
            require(expected == step, "stored unit disagrees with MPFR")
            scaled = BIAS + endpoint / step
            require(
                math.ceil(scaled) + math.floor(scaled) == total,
                "target disagrees with MPFR",
            )
        units.append(step)
    return units


def sensitivity(name, mode, values, best):
    """Indices use the same reported columns across the whole sweep."""
    results = []
    for exponent in RATIOS:
        budget = Q(2) ** exponent * (
            ULP_TICKS if mode == "ulp" else TICKS * Q(2) ** (1 - SCALE[name])
        )
        require(
            budget.denominator == 1 and budget < OVERFLOW,
            "interval outside meter resolution",
        )
        point = int(budget)
        tally = {
            kind: 0 for kind in ("agree", "false_pass", "false_fail", "different_first")
        }
        passed = 0
        for exact, rounded in values:
            a = next((k for k, v in enumerate(exact) if v > point), None)
            b = next((k for k, v in enumerate(rounded) if v > point), None)
            tally[comparison(a, b)] += 1
            passed += a is None
        require(budget >= best or passed == 0, "a trace beat the exact floor")
        results.append(
            {
                "problem": name,
                "mode": mode,
                "log2_multiplier": exponent,
                "ticks": point,
                "attainable": int(budget >= best),
                "pass": passed,
                **tally,
            }
        )
    return results


def score_analysis(name, mode, p, raw, values, mp, double, rounded, table, measured):
    witness, best, idx, cut = optimum(table)
    require(
        (digest(witness), best, idx, cut)
        == tuple(measured[k] for k in ("witness", "minimum", "index", "cut")),
        "minimax certificate changed",
    )
    units = validate_table(mp, table, mode == "ulp")
    floor, ceiling = score_bounds(rounded, mp, units)
    require(max(floor) == max(ceiling) == best, "MPFR failed to confirm the optimum")
    mults = []
    j, i = divmod(idx, len(p.observe))
    stats = {
        "minimum": best,
        "index": idx,
        "step": j,
        "axis": p.variables[p.observe[i]],
        "max_error_ticks_not_capped": 0,
        "double_exact": 0,
    }
    rows = []
    for solver, x in values.items():
        score, k = portable_score(table, raw[solver])
        require(
            [score, k] == measured["outputs"][solver], f"{name} {solver} native score"
        )
        lower_bounds, upper_bounds = score_bounds(x, mp, units)
        require(
            lower_bounds == upper_bounds, "MPFR could not recover all scalar scores"
        )
        low, high = max(lower_bounds), max(upper_bounds)
        require(low == high and score == min(OVERFLOW, high), "MPFR score disagrees")
        require(
            min(OVERFLOW, lower_bounds[k]) == score,
            "MPFR witness score disagrees",
        )
        require(score >= best, "invalid lower bound")
        ref_values = [
            math.ceil(abs(v - y) / unit)
            for v, y, unit in zip(x, rounded, units, strict=True)
        ]
        mults.append((lower_bounds, ref_values))
        ref = max(ref_values)
        dlow, dhigh = score_bounds(x, double, units)
        dl, dh = max(dlow), max(dhigh)
        require(dl <= high <= dh, "double CAPD failed to include MP score")
        stats["double_exact"] += dl == dh
        stats["max_error_ticks_not_capped"] = max(
            high, stats["max_error_ticks_not_capped"]
        )
        rows.append(
            {
                "problem": name,
                "solver": solver,
                "mode": mode,
                "score": score if score < OVERFLOW else "overflow",
                "witness": k,
                "optimal": int(score == best),
                "mp_ticks": high,
                "rounded_ticks": ref,
                "double_lower": dl,
                "double_upper": dh,
            }
        )
    good = [r for r in rows if r["score"] != "overflow"]
    stats["in_range"] = len(good)
    stats["optimal"] = sum(row["optimal"] for row in rows)
    stats["identical_to_rounded"] = sum(row["rounded_ticks"] == 0 for row in rows)
    stats["optimal_different"] = sum(
        row["optimal"] and row["rounded_ticks"] > 0 for row in rows
    )
    stats["distinct_files"] = len(set(raw.values()))
    stats["optimal_files"] = len({raw[row["solver"]] for row in rows if row["optimal"]})
    pairs = [
        (a["score"] - b["score"], a["rounded_ticks"] - b["rounded_ticks"])
        for a, b in combinations(good, 2)
    ]
    stats.update(
        {
            "pairs": len(pairs),
            "false_ties": sum(a != 0 and b == 0 for a, b in pairs),
            "missed_ties": sum(a == 0 and b != 0 for a, b in pairs),
            "reversed": sum(a * b < 0 for a, b in pairs),
        }
    )
    return rows, stats, sensitivity(name, mode, mults, best)


def csv_rows(rows):
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def median_time(series, n=3):
    require(len(series) == n and min(series) > 0, "incomplete timing data")
    return median(series)


def compute(out=OUT):
    archive = traces(out)
    reported = json.loads((out / "timings.json").read_text())["benchmarks"]
    summaries = {}
    comparisons = []
    scores = []
    sweep = []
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
        meter = label if label in ("meter", "ulp") else None
        proposal = propose(p, 12, 144, encoding(meter))
        table = table_for(p, proposal, key, measured, meter)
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
            if name in proposals:
                require(
                    proposals[name] == proposal.rows,
                    "guide depends on the accuracy target",
                )
            else:
                proposals[name] = proposal.rows
            if meter:
                stats.pop("empty")
                stats.pop("first_empty")
                rows, report, sensitivity_rows = score_analysis(
                    name, meter, p, *data[name], table, measured
                )
                scores += rows
                sweep += sensitivity_rows
                stats.update(report)
                t = measured["full"]
                stats["full_ns"] = median_time(t["ns"], 9) / t["runs"]
                summaries[key] = stats
                continue
            inspect_bounds(name, p, proposal, mp, double)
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
    require(
        len(comparisons) == 670 and len(scores) == 402 and len(sweep) == 72,
        "missing decisions",
    )
    return {
        "summary.json": json.dumps(summaries, indent=2) + "\n",
        "decisions.csv": csv_rows(comparisons),
        "scores.csv": csv_rows(scores),
        "sweep.csv": csv_rows(sweep),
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
