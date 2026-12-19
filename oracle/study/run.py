"""Time compilation and the Rattle scanner. Use a fresh output directory."""

import argparse
import gzip
import json
import os
from pathlib import Path
import platform
import subprocess
import tempfile
import time

from cases import EXAMPLES, NAMES, OUT, benchmarks, traces, physical, project

from ode_oracle import encoding
from certificate import digest, manifest, render, verify
from model import Model, propose
from ode_oracle import portable, scan, measure as native_score
from ticks import optimum, portable_score


def cases():
    for label in ("ulp", "meter"):
        for name in NAMES:
            yield name, label, Model.load(EXAMPLES / (name + ".json"))
    yield from benchmarks()
    yield physical()
    for name in ("logistic", "predator", "precision"):
        yield name, "demo", Model.load(EXAMPLES / (name + ".json"))


def record_mp(out, driver):
    for name in NAMES:
        data = subprocess.check_output([driver, name])
        (out / (name + ".mp.gz")).write_bytes(gzip.compress(data, mtime=0))


def compile_one(p, file, meter):
    propose_times = []
    check_times = []
    for repeat in range(3):
        start = time.perf_counter_ns()
        proposal = propose(p, 12, 144, encoding(meter))
        data = proposal.pack()
        source = render(p, proposal, data, 144, meter)
        file.write_text(source)
        propose_times.append(time.perf_counter_ns() - start)
        check_times.append(verify(file))
    return data, {
        "generate_ns": propose_times,
        "verify_ns": check_times,
        "proof_bytes": len(source.encode()),
        "table_bytes": len(data),
        "proof": digest(source.encode()),
        "table": digest(data),
        "radius": str(proposal.rows[-1][1]),
    }


def timings(binary, table, trace, reply, count, meter=False):
    mode = ["meter"] if meter else []
    run = subprocess.run(
        [binary, table, trace, *mode, str(count)], capture_output=True, text=True
    )
    label, *rows = run.stdout.splitlines()
    ns = [int(r[3:]) for r in rows if r.startswith("ns ")]
    if (
        run.returncode != (0 if meter else reply[0])
        or label != f"{reply[0]} {reply[1]}"
        or len(ns) != 9
        or min(ns) <= 0
    ):
        raise ValueError(f"bad timing run: {run.stdout}")
    return {"runs": count, "ns": ns}


def measure(out, archive, binary, mp, keep, extend):
    out.mkdir(exist_ok=True, parents=True)
    raw = traces(archive)
    if mp:
        record_mp(out, mp)
    facts = {
        "native_sha256": digest(binary.read_bytes()),
        "python": platform.python_version(),
        "system": platform.system(),
        "kernel": platform.release(),
        "machine": platform.machine(),
        "cpus": sorted(os.sched_getaffinity(0)),
        "benchmarks": {},
    }
    if mp:
        facts["mp_sha256"] = digest(mp.read_bytes())
    if extend:
        prior = json.loads((out / "timings.json").read_text())
        if any(facts[k] != prior.get(k) for k in facts if k != "benchmarks"):
            raise ValueError("benchmark configuration changed")
        facts = prior
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        proof = manifest(root)
        for name, label, p in cases():
            stem = f"{name}-{label}"
            if stem in facts["benchmarks"]:
                continue
            print("Compiling", stem, flush=True)
            meter = label if label in ("meter", "ulp") else None
            data, stats = compile_one(p, proof, meter)
            table = root / ("targets.bin" if meter else "windows.bin")
            table.write_bytes(data)
            if keep:
                dst = out / stem
                dst.mkdir(exist_ok=True)
                manifest(dst).write_bytes(proof.read_bytes())
                (dst / table.name).write_bytes(data)
            results = {}
            trace = root / "candidate.f64"
            if meter:
                example, best, index, cut = optimum(data)
                trace.write_bytes(example)
                if native_score(binary, table, trace) != (best, index):
                    raise ValueError(f"{name} witness does not attain the lower bound")
                stats.update(
                    {
                        "minimum": best,
                        "index": index,
                        "cut": cut,
                        "witness": digest(example),
                    }
                )
            native = native_score if meter else scan
            reference = portable_score if meter else portable
            group = {
                solver: project(p, row) for solver, row in raw.get(name, {}).items()
            }
            for solver, row in group.items():
                trace.write_bytes(row)
                result = native(binary, table, trace)
                if result != reference(data, row):
                    raise ValueError(f"scan disagrees for {solver}")
                results[solver] = result
            if results:
                stats["outputs"] = results
                # Time full scans using a real high-precision trace. Measure
                # early return on an actual low-accuracy solver separately.
                for which, solver in (
                    ("full", "heyoka-f128-32-high"),
                    ("early", "scipy-RK45-4"),
                ):
                    if meter and which == "early":
                        continue
                    trace.write_bytes(group[solver])
                    result = results[solver]
                    if not meter and result[0] != (0 if which == "full" else 1):
                        raise ValueError(f"{which} scan has unexpected outcome")
                    count = (
                        1_000_000 // (len(data) // 16) + 1
                        if which == "full"
                        else 100_000
                    )
                    stats[which] = {
                        "solver": solver,
                        **timings(binary, table, trace, result, count, meter),
                    }
            facts["benchmarks"][stem] = stats
            path = out / "timings.json"
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(facts, indent=2) + "\n")
            tmp.replace(path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--traces", type=Path, default=OUT)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--mp", type=Path, help="also collect MPFR CAPD data")
    parser.add_argument(
        "--keep", action="store_true", help="retain the AnTT projects and tables"
    )
    parser.add_argument(
        "--extend",
        action="store_true",
        help="add new cases to a run under the same settings",
    )
    args = parser.parse_args()
    measure(args.out, args.traces, args.binary, args.mp, args.keep, args.extend)
