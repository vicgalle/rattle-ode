"""Replay the numerical proofs in both AnTT kernels on Linux.

The temporary cache starts empty. With --study we regenerate every trial
from the repository, match the digests, and check the modules together.
This is separate from the timed, no-cache checks in proofs.py.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import accuracy
import recordings
from proofs import LIMIT, TOLERANCE, inputs, project, proposal
from certificates import render
from tableau import ROOT, antt
from witnesses import PROBLEMS, trace

THEOREMS = [
    "Validation.certify",
    "Checkpoints.link",
    "Flow.unique",
    "Recording.agrees",
    "Recording.transfer",
    "Recording.earliest",
    "TwoSided.first",
    "Maximum.bounds",
    "Maximum.compare",
    "TwoSided.certify",
    "TwoSided.accept",
    "TwoSided.reject",
    "TwoSided.refute",
    "Horizon.last",
    "TopTrace.event",
    "LorenzTrace.event",
    "DuffingTrace.event",
    "Driven.exact",
    "Driven.unique",
    "Driven.barrier",
    "LabResults.top_sample",
    "LabResults.lorenz_solution",
    "LabResults.lorenz_sample",
    "LabResults.duffing_sample",
    "EulerTop.trace_time",
    "Flight.no_truncation",
    "Flight.stationary",
    "Flight.loss",
    "Flight.coarse_exact",
    "Flight.displacements",
    "Flight.exceeds",
]


def trials(folder, out):
    """Emit the exact modules used for the published results."""
    folder.mkdir()
    root = project(folder)
    modules, names = [], []

    raw = recordings.recordings(out)
    aux = json.loads((out / "accuracy.json").read_text())

    def write(name, source, result, theorems):
        if result is not None and (
            hashlib.sha256(source.encode()).hexdigest()
            != result["check"]["source_sha256"]
        ):
            raise ValueError(
                f"{name}: generated source differs from the measured module"
            )
        (root.parent / (name + ".antt")).write_text(source)
        modules.append("pub mod " + name)
        names.extend(f"trial.{name}.{theorem}" for theorem in theorems)

    for states, stem in [(False, "proofs"), (True, "checkpoints")]:
        direct = json.loads((out / (stem + ".json")).read_text())
        for (p, k, n), grid, horizon in zip(
            inputs(), direct["grids"], direct["horizons"], strict=True
        ):
            tag = ("Marked" if states else "") + p.name.title() + str(k)
            _, code = proposal(p, k, n, states)
            write("Grid" + tag, code, grid, ["certified", "event"])
            points = trace(p, k, horizon["last"] + 1)
            code = render(p, k, points, event=False, tolerance=TOLERANCE, states=states)
            write("Limit" + tag, code, horizon, ["horizon"])

    for p, guide in zip(PROBLEMS, aux["guides"], strict=True):
        result, code = accuracy.proposal(p)
        items = ["reference", "event"]
        items.extend("ratio" + str(row["power"]) for row in result["grids"][:-1])
        for row in result["grids"]:
            k = str(row["power"])
            items.extend(["error" + k, row["verdict"] + k])
            if row["first"]:
                items.append("first" + k)
            if p.name == "duffing" and row["verdict"] == "exceeds":
                items.append("displacement" + k)
        write("Accuracy" + p.name.title(), code, guide, items)
        for row in result["grids"]:
            k = row["power"]
            name = "Native" + p.name.title() + str(k)
            source = recordings.render(p, k, row["steps"], raw, row)
            write(name, source, None, ["matches", "observed", "decision"])

    root.write_text("\n".join(modules) + "\n")
    print(
        f"Regenerated {len(modules)} modules. All measured source digests agree.",
        flush=True,
    )
    return names


def check(folder, jobs, out=None):
    core = os.getenv("ANTT_CORE") or str(
        Path(shutil.which(antt()) or antt()).with_name("antt-core")
    )
    names = ["convergence." + name for name in THEOREMS]
    roots = [ROOT / "analysis/src"]
    if out is not None:
        names += trials(folder / "trials", out)
        roots.append(folder / "trials/src")
    cache = folder / "cache"
    cache.mkdir()
    env = dict(os.environ, ANTT_CACHE_DIR=str(cache))
    flags = ["-j", str(jobs), "--step-limit", str(LIMIT)]
    for root in roots:
        subprocess.run([antt(), "check", *flags, root], env=env, check=True)

    print("Checking the elaborated terms in the main and proved kernels.", flush=True)
    show = [arg for name in names for arg in ("--show", name)]
    run = subprocess.run(
        [
            core,
            "--kernel",
            "both",
            "--allow-native-ext",
            "nat",
            "--hashes",
            *flags,
            *show,
            cache,
        ],
        text=True,
        stdout=subprocess.PIPE,
    )
    if run.returncode:
        print(run.stdout[-3000:])
        run.check_returncode()
    items = re.findall(
        r'content hash of the statement of "([^"]+)": ([a-f0-9]{64})', run.stdout
    )
    if set(name for name, _ in items) != set(names) or len(items) != len(names):
        raise ValueError("the core checker did not report every requested theorem")
    if run.stdout.count("axioms: none") != len(
        names
    ) or not run.stdout.rstrip().endswith("passed"):
        raise ValueError("incomplete core check")
    for line in run.stdout.splitlines():
        if line.startswith("kernel:") or " modules checked" in line:
            print(line)
    print(f"Both kernels passed. No axioms for the {len(names)} selected declarations.")
    return dict(items)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--study", action="store_true", help="also check the 78 experiment modules"
    )
    parser.add_argument(
        "--out", type=Path, default=Path(__file__).resolve().parent / "results"
    )
    parser.add_argument(
        "--emit", type=Path, help="keep a standalone trial project in a new directory"
    )
    parser.add_argument(
        "--hashes", type=Path, help="write the statement digests reported by antt-core"
    )
    parser.add_argument(
        "--compare",
        type=Path,
        help="require the same statement hashes as a previous replay",
    )
    parser.add_argument("-j", "--jobs", type=int, default=4)
    args = parser.parse_args()
    if args.emit and (args.compare or args.hashes):
        parser.error("--emit writes the project without running the kernels")
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.emit:
        trials(args.emit.resolve(), args.out)
        return
    with tempfile.TemporaryDirectory() as work:
        result = check(Path(work), args.jobs, args.out if args.study else None)
    if args.compare:
        expected = json.loads(args.compare.read_text())
        if result != expected:
            raise ValueError(f"statement hashes differ from {args.compare}")
        print(f"All statement hashes agree with {args.compare}.")
    if args.hashes:
        args.hashes.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
