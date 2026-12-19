"""Recheck every grid and determine a stopping index for the error monitor."""

import argparse
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from certificates import render, ticks
from tableau import ROOT, antt
from witnesses import PROBLEMS, bracket, trace

TOLERANCE = Fraction(1, 10**6)
EVENT_SCALE = 10**14
LIMIT = 500_000_000


def inputs():
    for p in PROBLEMS:
        for power in range(p.power - 2, p.power + 3):
            yield p, power, int(p.end * 2**power)


def project(folder):
    """Use a separate AnTT root. The library under test remains untouched."""
    analysis = ROOT / "analysis"
    mounts = json.loads((analysis / "antt-project.json").read_text())["mounts"]
    mounts["convergence"] = "."
    rel = {
        name: os.path.relpath((analysis / path).resolve(), folder.resolve())
        for name, path in mounts.items()
    }
    manifest = {"name": "trial", "mounts": rel, "native-extensions": ["nat"]}
    (folder / "antt-project.json").write_text(json.dumps(manifest))
    (folder / "src").mkdir()
    return folder / "src" / "Lib.antt"


def run_check(file, source, repeats=3):
    """Measure the complete process with dependency checking and the local module."""
    file.write_text(source)
    times, kernels, local = [], [], []
    for _ in range(repeats):
        start = time.perf_counter_ns()
        proc = subprocess.run(
            [antt(), "report", "--no-cache", "--step-limit", str(LIMIT), file],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        times.append(time.perf_counter_ns() - start)
        if proc.returncode:
            subprocess.run(
                [antt(), "check", "--no-cache", "--step-limit", str(LIMIT), file]
            )
            raise RuntimeError(f"AnTT refused {file}: {proc.stderr.decode()[:500]}")
        report = json.loads(proc.stdout)
        trust = report["trust"]
        if (
            report["verdict"] != "accepted"
            or trust["native_extensions"] != ["nat"]
            or any(
                trust[key]
                for key in (
                    "assumed",
                    "on_trust",
                    "on_trust_elsewhere",
                    "cached_with_natives",
                )
            )
        ):
            raise RuntimeError(f"unacceptable verdict or trust report: {trust}")
        if report["unused_use"] or any(report["holes"].values()) or report["stopped"]:
            raise RuntimeError(f"Warnings or holes: {report['unused_use']}")
        counts = report["counters"]
        kernels.append(counts["kernel_micros"])
        local.append(counts["kernel_micros"] + counts["elab_micros"])
    return {
        "source_sha256": hashlib.sha256(source.encode()).hexdigest(),
        "bytes": len(source.encode()),
        "wall_ns": times,
        "module_us": local,
        "kernel_us": kernels,
        "kernel_steps": counts["kernel_steps"],
        "kernel_peak_bytes": counts["kernel_peak_bytes"],
        "verdict": report["verdict"],
        "declarations": len(report["declarations"]),
    }


def proposal(p, k, n, states=False):
    data = trace(p, k, n)
    if len(data.curves) != n:
        raise ValueError(f"{p.name} k={k} failed before t={p.end}")
    return data, render(p, k, data, denominator=EVENT_SCALE, states=states)


def horizon(p, k, states=False):
    n = 1
    while True:
        data = trace(p, k, n)
        if data.radii[-1] > TOLERANCE:
            break
        n *= 2
    # Keep the first step exceeding the target, so that maximality is checked.
    stop = next(j for j, r in enumerate(data.radii) if r > TOLERANCE)
    data = trace(p, k, stop)
    source = render(p, k, data, event=False, tolerance=TOLERANCE, states=states)
    return data, source


def machine():
    cpu = platform.processor()
    if Path("/proc/cpuinfo").exists():
        cpu = next(
            line.split(":")[1].strip()
            for line in Path("/proc/cpuinfo").read_text().splitlines()
            if line.startswith("model name")
        )
    return {
        "cpu": cpu,
        "affinity": sorted(os.sched_getaffinity(0))
        if hasattr(os, "sched_getaffinity")
        else None,
        "system": platform.system(),
        "kernel": platform.release(),
        "python": platform.python_version(),
        "antt": subprocess.check_output([antt(), "--version"], text=True).strip(),
    }


def measure(p, k, n, file, repeats, states):
    build = []
    for _ in range(repeats):
        start = time.perf_counter_ns()
        data, source = proposal(p, k, n, states)
        build.append(time.perf_counter_ns() - start)
    check = run_check(file, source, repeats)
    lo, hi, cell = bracket(p, k, data, EVENT_SCALE)
    print(
        f"{p.name} 2^-{k}  {n} steps  {float(data.radii[-1]):.6g}  "
        f"{statistics.median(check['wall_ns']) * 1e-9:.3f} s",
        flush=True,
    )
    return {
        "problem": p.name,
        "power": k,
        "steps": n,
        "radius_ticks": ticks(data.radii[-1]),
        "bracket": [lo, hi, EVENT_SCALE],
        "event_prefix": cell,
        "event_radius_ticks": ticks(data.radii[cell]),
        "proposal_ns": build,
        "check": check,
    }


def longest(p, k, file, repeats, states):
    data, source = horizon(p, k, states)
    check = run_check(file, source, repeats)
    count = len(data.curves) - 1
    print(f"{p.name} 2^-{k}  last within {TOLERANCE} at step {count}", flush=True)
    return {
        "problem": p.name,
        "power": k,
        "last": count,
        "last_ticks": ticks(data.radii[-2]),
        "next_ticks": ticks(data.radii[-1]),
        "check": check,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument(
        "--resume", action="store_true", help="reuse complete rows on this machine"
    )
    parser.add_argument(
        "--states", action="store_true", help="also checkpoint the binary64 state"
    )
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    results = {
        "machine": machine(),
        "step_limit": LIMIT,
        "repeats": args.repeats,
        "tolerance": str(TOLERANCE),
        "grids": [],
        "horizons": [],
    }
    if args.states:
        results["state_checkpoints"] = True
    if args.resume and args.out.exists():
        previous = json.loads(args.out.read_text())
        if args.states != previous.get("state_checkpoints", False):
            raise ValueError("changed checkpoint mode during resume")
        for key in ("machine", "step_limit", "repeats", "tolerance"):
            if results[key] != previous[key]:
                raise ValueError(f"changed {key} during resume")
        results = previous

    def save():
        tmp = args.out.with_suffix(".tmp")
        tmp.write_text(json.dumps(results, indent=2) + "\n")
        tmp.replace(args.out)

    with tempfile.TemporaryDirectory() as work:
        file = project(Path(work))
        for kind in ("grids", "horizons"):
            for p, k, n in inputs():
                previous = next(
                    (
                        row
                        for row in results[kind]
                        if row["problem"] == p.name and row["power"] == k
                    ),
                    None,
                )
                if previous is not None:
                    if kind == "grids":
                        _, source = proposal(p, k, n, args.states)
                    else:
                        _, source = horizon(p, k, args.states)
                    if (
                        hashlib.sha256(source.encode()).hexdigest()
                        != previous["check"]["source_sha256"]
                    ):
                        raise ValueError(
                            f"source changed on resume: {kind} {p.name} k={k}"
                        )
                    old = previous["check"]
                    missing = args.repeats - len(old["wall_ns"])
                    if missing < 0 or (kind == "grids" and missing):
                        raise ValueError(f"unexpected repetition count in {kind}")
                    if missing:
                        print(
                            f"{kind} {p.name} k={k}: {missing} more checks", flush=True
                        )
                        extra = run_check(file, source, missing)
                        for key in (
                            "bytes",
                            "source_sha256",
                            "verdict",
                            "declarations",
                        ):
                            if extra[key] != old[key]:
                                raise ValueError(f"unexpected change to {key}")
                        for key in ("wall_ns", "kernel_us", "module_us"):
                            old[key].extend(extra[key])
                        save()
                    continue
                if kind == "grids":
                    row = measure(p, k, n, file, args.repeats, args.states)
                else:
                    row = longest(p, k, file, args.repeats, args.states)
                results[kind].append(row)
                save()


if __name__ == "__main__":
    main()
