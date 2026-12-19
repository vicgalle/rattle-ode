"""Audit the extension, optionally rerunning the native checker on every file."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path
import tempfile

from cases import OUT, NAMES, traces
from coverage import MODES, problem
from extend import generate, selection
from problems import SUITE
from reference import parse_mp, nearest, errors, first
from verify import csv_rows, inspect_bounds, require, save, score_bounds, validate_table
from model import propose
from ode_oracle import measure, portable, scan
from ticks import optimum, OVERFLOW, portable_score


def archives(out):
    return {**traces(out), **traces(out / "extra", SUITE[len(NAMES) :], 66)}


def declarations(out):
    return json.loads((out / "extended.json").read_text())


def verified_source(spec, record, proposal=None):
    facts, source, table = generate(spec, proposal)
    require(record["status"] == "accepted", f"{spec} was refused")
    for k, v in facts.items():
        require(record[k] == v, f"{spec} {k} changed")
    return source, table


def audit(job):
    spec, out, binary = job
    name, mode, order, bits = spec
    key = name + "-" + mode
    record = declarations(out)[key]
    p = problem(name)
    proposal = propose(p, order, bits, MODES[mode])
    _, table = verified_source(spec, record, proposal)
    group = archives(out)[name]
    values = errors(group)
    mp, times = parse_mp(out / "extended-mp" / (name + ".gz"))
    require(not times and len(mp) == len(table) // 16, "wrong MP data")
    rounded = nearest(mp)
    fixed = mode == "fixed"
    if fixed:
        inspect_bounds(name, p, proposal, mp, mp)
        minimum = None
    else:
        units = validate_table(mp, table, mode == "ulp")
        example, minimum, witness, _ = optimum(table)
        low, high = score_bounds(rounded, mp, units)
        require(max(low) == max(high) == minimum, key + " minimum differs from MP")
    results = []
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "table"
        tmp = Path(work) / "trace"
        path.write_bytes(table)
        if binary and not fixed:
            tmp.write_bytes(example)
            require(
                measure(binary, path, tmp) == (minimum, witness),
                key + " witness failed",
            )
        for solver, data in group.items():
            samples = values[solver]
            a, b = (portable if fixed else portable_score)(table, data)
            if binary:
                tmp.write_bytes(data)
                answer = (scan if fixed else measure)(binary, path, tmp)
                require(answer == (a, b), f"{key} {solver} native disagreement")
            if fixed:
                require(a in (0, 1), key + " invalid trace")
                lo = first(samples, [h for _, h in mp], p.atol)
                hi = first(samples, [low for low, _ in mp], p.atol)
                require(
                    lo == hi == (b if a else None), key + " MP first failure disagrees"
                )
                rounded_value = first(samples, rounded, p.atol)
                exact_value = lo
            else:
                lo, hi = score_bounds(samples, mp, units)
                require(
                    lo == hi
                    and a == min(max(lo), OVERFLOW)
                    and a == min(lo[b], OVERFLOW),
                    key + " score or witness not confirmed by MP",
                )
                require(a >= minimum, key + " beat the proven floor")
                exact_value = max(lo)
                rounded_value = max(
                    math.ceil(abs(x - y) / tau)
                    for x, y, tau in zip(samples, rounded, units, strict=True)
                )
            results.append(
                {
                    "problem": name,
                    "mode": mode,
                    "solver": solver,
                    "result": a,
                    "index": b,
                    "reference": exact_value,
                    "rounded_reference": rounded_value,
                    "optimal": None if fixed else int(a == minimum),
                }
            )
    print(key, len(mp), "cells,", len(results), "traces", flush=True)
    stats = {
        "problem": name,
        "mode": mode,
        "order": order,
        "bits": bits,
        "cells": len(mp),
        "max_mp_width": float(max(h - low for low, h in mp)),
        "traces": len(results),
        "distinct": len(set(group.values())),
        "minimum": minimum,
        "index": None if fixed else record["witness"],
        "optimal": None if fixed else sum(r["optimal"] for r in results),
        "optimal_different": None
        if fixed
        else sum(r["optimal"] and r["rounded_reference"] != 0 for r in results),
        "overflow": None if fixed else sum(r["result"] == OVERFLOW for r in results),
        "pass": sum(r["result"] == 0 for r in results) if fixed else None,
    }
    return stats, results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    specs = selection(args.out)
    require(
        {n + "-" + m for n, m, _, _ in specs} == set(declarations(args.out)),
        "wrong module set",
    )
    summary = []
    all_rows = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for report, rows in pool.map(
            audit, [(spec, args.out, args.binary) for spec in specs]
        ):
            summary.append(report)
            all_rows.extend(rows)
    save(
        args.out,
        {
            "extended_summary.csv": csv_rows(summary),
            "extended_runs.csv": csv_rows(all_rows),
        },
        args.write,
    )
    print(
        "Validated",
        len(all_rows),
        "readings",
        "including Rattle" if args.binary else "in Python",
    )


if __name__ == "__main__":
    main()
