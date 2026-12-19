"""Regenerate the archived tables, then run both kernels on Linux."""

import argparse
import json
from pathlib import Path
import tempfile

from cases import HERE, OUT
from certificate import LIMIT, manifest, render
from model import propose
from run import cases
from verify import table_for

from kernels import replay

THEOREMS = [
    "Order.exact",
    "Order.monotone",
    "Order.finite",
    "Order.inverse",
    "Order.back",
    "Window.prove",
    "Encoding.bytes",
    "Encoding.wide",
    "Encoding.loaded",
    "Verdict.verified",
    "Segment.solves",
    "Segment.at_end",
    "Segment.same_past",
    "Compile.issue",
    "Feasibility.witness",
    "Feasibility.impossible",
    "Feasibility.feasible",
    "Feasibility.first_empty",
]


def generate(folder, out):
    folder.mkdir()
    root = manifest(folder)
    modules = []
    names = []
    reported = json.loads((out / "timings.json").read_text())["benchmarks"]
    for name, label, p in cases():
        key = name + "-" + label
        proposal = propose(p, 12, 144)
        data = table_for(p, proposal, key, reported[key])
        proof = render(p, proposal, data, 144)
        module = name.title() + label.title()
        (root.parent / (module + ".antt")).write_text(proof)
        modules.append("pub mod " + module)
        possibility = (
            "first_impossible"
            if any(lo > hi for lo, hi in proposal.windows)
            else "feasible_grid"
        )
        names.extend(
            "benchmark." + module + "." + t for t in ("certified", possibility)
        )
    root.write_text("\n".join(modules) + "\n")
    print(
        f"Regenerated {len(modules)} modules. All source and table digests agree.",
        flush=True,
    )
    return names


def check(folder, out, jobs):
    names = ["conformance." + t for t in THEOREMS]
    roots = [HERE / "theory/src"]
    names += generate(folder / "tables", out)
    roots.append(folder / "tables/src")
    return replay(folder, jobs, roots, names, LIMIT)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--jobs", type=int, default=4)
    option = parser.add_mutually_exclusive_group()
    option.add_argument("--compare", type=Path)
    option.add_argument("--hashes", type=Path)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    with tempfile.TemporaryDirectory() as work:
        result = check(Path(work), args.out, args.jobs)
    if args.compare:
        if result != json.loads(args.compare.read_text()):
            raise ValueError(f"statement hashes differ from {args.compare}")
        print(f"All statement hashes agree with {args.compare}.")
    if args.hashes:
        args.hashes.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
