"""Regenerate the archived tables, then run both kernels on Linux."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
import tempfile

from cases import HERE, OUT
import fixed_ulp
from resolution import Budgets
from ode_oracle import catalog, encoding
from certificate import (
    LIMIT,
    manifest,
    render,
    with_reference_checks,
    claim_text,
    scores,
    digest,
)
from model import propose
from run import cases
from verify import table_for, require, csv_rows
from ranges import unique
from ticks import optimum, OVERFLOW

from kernels import replay
from extend import selection
from validate import archives, declarations, verified_source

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
    "Fractions.exact",
    "Series.defect",
    "Segment.solves",
    "Segment.at_end",
    "Segment.same_past",
    "Compile.issue",
    "Feasibility.witness",
    "Feasibility.impossible",
    "Feasibility.feasible",
    "Feasibility.first_empty",
    "Ticks.success",
    "Ticks.failure",
    "Magnitude.brackets",
    "Point.enclose",
    "Point.huge",
    "Target.prove",
    "Price.decide",
    "Meter.verified",
    "Lower.lower",
    "Witness.meets",
    "Minimum.prove",
    "Spacing.calibrate",
    "Spacing.recognize",
    "Spacing.units",
    "Proxy.exact",
    "Proxy.optimal",
    "Closest.nearest",
    "Rounding.prove",
    "Against.upper",
    "Against.least",
    "Trace.replay",
    "Receipt.prove",
    "Storage.admitted",
    "Storage.represent",
    "Storage.separate",
    "Storage.injective",
    "Storage.required_codes",
    "Storage.storage",
    "Storage.roundtrip",
    "Storage.sufficient",
    "Storage.optimal",
    "Storage.classify",
    "LocalStorage.count_states",
    "LocalStorage.admitted",
    "LocalStorage.complete",
    "LocalStorage.boundary",
    "LocalStorage.separate",
    "LocalStorage.injective",
    "LocalStorage.required_codes",
    "LocalStorage.storage",
    "LocalStorage.roundtrip",
    "LocalStorage.sufficient",
    "LocalStorage.optimal",
    "LocalStorage.class_bound",
    "LocalStorage.decode_class",
    "LocalStorage.classify",
    "LocalStorage.all_budgets",
    "LocalStorage.determine",
    "OneUlp.count_states",
    "OneUlp.correct",
    "OneUlp.distinct",
    "OneUlp.admitted",
    "OneUlp.complete",
    "OneUlp.classify",
    "OneUlp.class_bound",
    "OneUlp.decode_class",
    "OneUlp.required_codes",
    "OneUlp.storage",
    "OneUlp.optimal",
    "OneBytes.bytes",
    "OneBytes.legal",
    "OneBytes.loaded",
    "OneCheck.scalar",
    "OneCheck.verified",
    "OneCheck.specialize",
    "HalfUlp.lattice",
    "HalfUlp.condition",
    "HalfUlp.relax",
    "HalfUlp.strict",
    "HalfUlp.prove",
    "Supplement.recover_code",
    "Supplement.sufficient",
    "Supplement.witnesses",
    "Supplement.storage",
    "Supplement.four",
    "Supplement.symbols",
    "Resolution.class_bound",
    "Resolution.complete",
    "Resolution.all_budgets",
    "Resolution.decode_class",
    "Resolution.classify",
    "Resolution.determine",
    "Resolution.injective",
    "Resolution.required_codes",
    "Resolution.grid",
    "Resolution.count_states",
    "Resolution.limits",
    "Resolution.storage",
    "Resolution.optimal",
    "WholeUlps.midpoint",
    "WholeUlps.count_states",
    "WholeUlps.class_bound",
    "WholeUlps.classify",
    "WholeUlps.admitted",
    "WholeUlps.complete",
    "WholeUlps.decode_class",
    "WholeUlps.injective",
    "WholeUlps.required_codes",
    "WholeUlps.limits",
    "WholeUlps.storage",
    "WholeUlps.optimal",
    "WholeUlps.strict",
    "WholeUlps.one_guard",
    "WholeUlps.two_guards",
    "WholeUlps.collision",
    "Projection.dyadic",
    "Projection.integers",
    "Projection.layout",
    "Projection.read",
    "Projection.specialize",
]


def make_module(job):
    path, case, record, extra = job
    name, label, *details = case
    module = ("Extra" if extra else "") + name.title() + label.title()
    key = name + "-" + label
    if extra:
        proof, data = verified_source(case, record)
        ticks = label != "fixed"
        possible = "feasible_grid"
        steps = record["steps"]
    else:
        p = details[0]
        meter = label if label in ("meter", "ulp") else None
        proposal = propose(p, 12, 144, encoding(meter))
        data = table_for(p, proposal, key, record, meter)
        proof = render(p, proposal, data, 144, meter)
        ticks = bool(meter)
        possible = (
            "first_impossible"
            if any(lo > hi for lo, hi in proposal.windows)
            else "feasible_grid"
        )
        steps = p.steps
    tests = ["certified"]
    if ticks:
        proof = with_reference_checks(proof, steps, record["minimum"])
        tests += ["spacing", "best", "nearest", "optimal_margin"]
        if label == "ulp":
            proof = (
                "use conformance.HalfUlp as Half\n"
                + proof
                + f"""
pub boundary : Half.Boundary problem table {steps} example
boundary = Half.prove problem table {steps} example certified spacing tt
"""
            )
            tests.append("boundary")
            if extra:
                proof = fixed_ulp.with_table(proof, fixed_ulp.pack(data), steps)
                tests += ["exact_bytes", "one_ulp"]
                for tag, family in (
                    ("whole", Budgets("whole", 512)),
                    ("sixteenth", Budgets("dyadic", 4)),
                ):
                    proof = family.proof(proof, family.pack(data), steps, tag)
                    tests.extend([tag + "_entries", tag + "_query"])
    else:
        tests.append(possible)
    (path / (module + ".antt")).write_text(proof)
    print("Generated", module, flush=True)
    return module, tests


def trace_modules(folder, out):
    groups = archives(out)
    info = declarations(out)
    compressed = gzip.decompress((HERE / "data/tables.bin.gz").read_bytes())
    index = catalog()
    cache = {}
    modules = set()
    rows = unique(out)
    require(csv_rows(rows) == (out / "ranges.csv").read_text(), "range summary differs")
    for row in rows:
        mode = row["mode"]
        name = row["problem"]
        key = name + "-" + mode
        if key not in cache:
            meta = index[name]["tables"][mode]
            stored = info[key]
            start = meta["offset"]
            table = compressed[start : start + stored["table_bytes"]]
            ref = optimum(table)[0]
            require(
                digest(table) == stored["table"] and digest(ref) == stored["example"],
                key + " pack differs",
            )
            cache[key] = table, ref
        trace = groups[name][row["example_solver"]]
        table, ref = cache[key]
        claim = scores(table, ref, trace)
        require(
            claim["score"] == row["exact"]
            and min(OVERFLOW, claim["reference"]) == row["rounded"]
            and claim["witness"] == row["witness"],
            key + " recorded score changed",
        )
        parent = "Extra" + name.title() + mode.title()
        module = "File" + name.title() + mode.title() + row["sha256"][:16]
        require(module not in modules, "duplicated theorem name")
        modules.add(module)
        source = f"""-- SHA-256 of the supplied file: {row["sha256"]}
from benchmark.{parent} use problem, table, example, certified, nearest
use conformance.Receipt as Receipt
from RattleFloats.Value use val
from reals.Rational.Rat use computes
from oracle use Bytes
from std.List use [], ◌∷◌

""" + claim_text(trace, claim, info[key]["steps"])
        (folder / (module + ".antt")).write_text(source)
        yield module


def apex_proof():
    """A separate, deliberately selected test for the spacing change at 1."""
    from model import Model
    from certificate import with_claim
    from guards import APEX

    p = Model.load(HERE / "examples/apex.json")
    proposal = propose(p, 4, 192, encoding("ulp"))
    data = proposal.pack()
    ref, minimum, _, _ = optimum(data)
    claim = scores(data, ref, APEX)
    require(
        claim == dict(score=10240, witness=1, reference=12288, reference_index=1),
        "apex score",
    )
    base = render(p, proposal, data, 192, "ulp")
    source = with_claim(
        with_reference_checks(base, p.steps, minimum), APEX, claim, p.steps
    )
    source = fixed_ulp.with_table(source, fixed_ulp.pack(data), p.steps)
    return (
        """use conformance.WholeUlps as Whole
use conformance.LocalStorage as Local
from conformance.Encoding use cell
from conformance.Ticks use tick
from conformance.Window use error
from oracle use level
from reals.Dedekind.Real use ℝ_field
from reals.Field.CompleteField use ◌≤◌
"""
        + source
        + """
pub odd_false_pass : (sol : Solution problem.model 1)
    → let w = cell table 1 in
      let x = get_or candidate 1 0 in
      Local.Pass (Local.side_of w) (Whole.odd 8192 (Local.index w)) x 8192
        × (error (target problem table sol 1) x ≤ tick (level w) 8192 → ⊥)
odd_false_pass sol =
    let w = cell table 1 in
    let x = get_or candidate 1 0 in
    let v = Whole.collision.2 in
    let m = Local.decision w _ (certified.cells sol 1 omega) x v.0 v.1 8192 omega in
    let q = Local.query (Local.side_of w) (Local.index w) x 8192
      Whole.collision.1 v.0 v.1 omega in
    (Whole.collision.5, λ h. Whole.collision.6 (q.0 (m.1 h)))
"""
    )


def generate(folder, out, jobs, files):
    folder.mkdir()
    root = manifest(folder)
    modules = []
    names = []
    reported = json.loads((out / "timings.json").read_text())["benchmarks"]
    records = declarations(out)
    tasks = [(root.parent, x, reported[x[0] + "-" + x[1]], False) for x in cases()]
    tasks += [
        (root.parent, x, records[x[0] + "-" + x[1]], True) for x in selection(out)
    ]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for module, tests in pool.map(make_module, tasks):
            modules.append("pub mod " + module)
            names.extend("benchmark." + module + "." + t for t in tests)
    if files:
        (root.parent / "FileApex.antt").write_text(apex_proof())
        modules.append("pub mod FileApex")
        names.extend(
            "benchmark.FileApex." + t
            for t in ("claim", "odd_false_pass", "exact_bytes", "one_ulp")
        )
        for module in trace_modules(root.parent, out):
            modules.append("pub mod " + module)
            names.append("benchmark." + module + ".claim")
    root.write_text("\n".join(modules) + "\n")
    print(
        f"Regenerated {len(modules)} modules. All source and table digests agree.",
        flush=True,
    )
    return names


def check(folder, out, jobs, files):
    names = ["conformance." + t for t in THEOREMS]
    roots = [HERE / "theory/src"]
    names += generate(folder / "tables", out, jobs, files)
    roots.append(folder / "tables/src")
    return replay(folder, jobs, roots, names, LIMIT)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument(
        "--tables-only", action="store_true", help="omit the per-file readings"
    )
    option = parser.add_mutually_exclusive_group()
    option.add_argument("--compare", type=Path)
    option.add_argument("--hashes", type=Path)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    with tempfile.TemporaryDirectory() as work:
        result = check(Path(work), args.out, args.jobs, not args.tables_only)
    if args.compare:
        expected = json.loads(args.compare.read_text())
        if args.tables_only:
            expected = {
                k: v for k, v in expected.items() if not k.startswith("benchmark.File")
            }
        if result != expected:
            raise ValueError(f"statement hashes differ from {args.compare}")
        print(f"All statement hashes agree with {args.compare}.")
    if args.hashes:
        args.hashes.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
