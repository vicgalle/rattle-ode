"""Generate and individually check the first complete proposal for each mode."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import tempfile
import time

from cases import OUT
from coverage import MODES, problem
from problems import SUITE, ORDERS
from certificate import digest, manifest, render, verify
from model import propose
from ticks import optimum


def selection(out=OUT):
    chosen = {}
    for file in ("coverage.csv", "retry.csv"):
        with (out / file).open() as stream:
            for row in csv.DictReader(stream):
                if row["status"] != "complete":
                    continue
                name = row["name"]
                mode = row["mode"]
                n, b = int(row["order"]), int(row["bits"])
                if (n, b) not in ORDERS:
                    raise ValueError(f"unlisted settings for {name}")
                chosen.setdefault((name, mode), (name, mode, n, b))
    return [
        chosen[name, mode] for name in SUITE for mode in MODES if (name, mode) in chosen
    ]


def generate(spec, proposal=None):
    name, mode, order, bits = spec
    p = problem(name)
    if proposal is None:
        proposal = propose(p, order, bits, MODES[mode])
    blob = proposal.pack()
    meter = mode if mode != "fixed" else None
    source = render(p, proposal, blob, bits, meter)
    result = {
        "order": order,
        "bits": bits,
        "cells": len(blob) // 16,
        "number_of_variables": len(p.variables),
        "steps": p.steps,
        "step": str(p.h),
        "proof": digest(source.encode()),
        "proof_bytes": len(source.encode()),
        "table": digest(blob),
        "table_bytes": len(blob),
        "radius": str(proposal.rows[-1][1]),
    }
    if meter:
        example, score, i, _ = optimum(blob)
        result.update({"example": digest(example), "minimum": score, "witness": i})
    else:
        result["empty"] = sum(a > b for a, b in proposal.windows)
    return result, source, blob


def run_one(job):
    spec, folder = job
    name, mode, *_ = spec
    key = name + "-" + mode
    start = time.perf_counter_ns()
    facts, source, blob = generate(spec)
    work = folder / key
    work.mkdir(exist_ok=True)
    file = manifest(work)
    file.write_text(source)
    (work / "table.bin").write_bytes(blob)
    facts["generate_ns"] = time.perf_counter_ns() - start
    try:
        facts["verify_ns"] = verify(file)
        facts["status"] = "accepted"
        print(key, "accepted", round(facts["verify_ns"] * 1e-9, 1), flush=True)
    except ValueError as error:
        facts["status"] = "refused"
        facts["error"] = str(error)
        print(key, "refused", str(error)[:160], flush=True)
    return key, facts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--only", nargs="+", choices=SUITE)
    parser.add_argument(
        "--profiles",
        type=Path,
        default=OUT,
        help="directory with coverage.csv and retry.csv",
    )
    args = parser.parse_args()
    specs = [
        s for s in selection(args.profiles) if args.only is None or s[0] in args.only
    ]
    with tempfile.TemporaryDirectory() as work, ProcessPoolExecutor(
        max_workers=args.jobs
    ) as pool:
        results = {}
        for key, facts in pool.map(run_one, [(spec, Path(work)) for spec in specs]):
            results[key] = facts
            tmp = args.out.with_suffix(".tmp")
            tmp.write_text(json.dumps(results, indent=2) + "\n")
            tmp.replace(args.out)
    if any(v["status"] != "accepted" for v in results.values()):
        raise SystemExit("One or more proposals were refused.")


if __name__ == "__main__":
    main()
