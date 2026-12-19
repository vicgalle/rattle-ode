"""Prove a two-sided bound for the actual maximum sampled RK4 error.

A fine dyadic guide is a list of guesses. Neither its generator nor a
convergence assumption is used in the theorem. The kernel checks the
guide against the IVP, then compares it to every binary64 grid.
"""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import tempfile
import time

from proofs import LIMIT, inputs, machine, project, run_check
from certificates import blocks, event_declarations, ticks
from reference import reference
from witnesses import PROBLEMS, SCALE, bracket, trace

EXTRA = 4
DIGITS = 50
ORDER = 24
TARGET = Fraction(1, 10**9)
EVENT_SCALE = 10**18
# Post hoc bounds for the 12 adjacent pairs in this study.
RATIO_LOW = Fraction(158, 10)
RATIO_HIGH = Fraction(1626, 100)


def auxiliary(p):
    power = p.power + EXTRA
    values, _ = reference(p, power, DIGITS, ORDER)
    points = [
        tuple(Fraction(int(Fraction(x) * SCALE), SCALE) for x in v) for v in values
    ]
    n = len(points) - 1
    data = trace(p, power, n, points=points)
    if len(data.curves) != n:
        raise ValueError(f"{p.name}: auxiliary enclosure failed")
    return power, data


def first_failure(p, k, gaps, radius):
    """Propose a violating sample and bound *every* earlier discrepancy."""
    previous = Fraction(0)
    for gap, j, i in gaps:
        if gap - radius > TARGET:
            if j == 0:
                raise ValueError(
                    f"{p.name}: this experiment expects valid initial data"
                )
            return {
                "step": j,
                "index": i,
                "gap_ticks": ticks(gap),
                "prior_ticks": ticks(previous),
            }
        if gap + radius > TARGET:
            raise ValueError(f"{p.name} k={k}: first violation undecided at {j}")
        previous = max(previous, gap)
    return None


def comparison(p, power, guide):
    """Propose both a maximum witness and an earliest-failure witness."""
    points = guide.states
    radius = guide.radii[-1]
    for problem, k, n in inputs():
        if p != problem:
            continue
        stride = 2 ** (power - k)
        coarse = trace(p, k, n)
        aligned = zip(coarse.states, points[::stride], strict=True)
        gaps = [
            max(
                (abs(Fraction(a) - b), j, i)
                for i, (a, b) in enumerate(zip(pair, row, strict=True))
            )
            for j, (pair, row) in enumerate(aligned)
        ]
        gap, j, i = max(gaps)
        if gap <= radius:
            raise ValueError(f"unresolved lower bound for {p.name}")
        first = first_failure(p, k, gaps, radius)
        physical_gap = abs(
            Fraction(coarse.states[-1][p.observable]) - points[-1][p.observable]
        )
        yield {
            "endpoint_gap_ticks": ticks(physical_gap),
            "problem": p.name,
            "power": k,
            "steps": n,
            "stride": stride,
            "gap_ticks": ticks(gap),
            "witness_step": j,
            "witness_index": i,
            "verdict": "exceeds" if first else "meets",
            "first": first,
        }


def axes(p):
    if len(p.initial) == 3:
        return ["none", "(some false)", "(some true)"]
    if len(p.initial) == 4:
        return ["none", "(some none)", "(some (some false))", "(some (some true))"]
    raise ValueError("unexpected number of coordinates")


def axis_imports(used):
    for module, names in (("Bool", ["false", "true"]), ("Option", ["some", "none"])):
        need = [s for s in names if s in used]
        if need:
            yield f"from std.{module} use " + ", ".join(need)


def rational(x):
    return f"({x.numerator} // {x.denominator})"


def render(p, power, data, comparisons, crossing):
    count = len(data.curves)
    axis, make = ("Four", "four") if len(p.initial) == 4 else ("Three", "triple")
    coords = axes(p)
    signed = ", negative" if any(x < 0 for row in data.states for x in row) else ""
    imports = [
        "from RattleFloats.Solve.Real use alike, atom, ring",
        "from RattleFloats.Value use val",
        "from convergence.Blocks use Block, Guard, Through, begin, join",
        "from convergence.Crossing use Event, crossing",
        "use convergence.Maximum as M",
        "from convergence.Observations use above",
        "from convergence.Reconstruction use Problem, dyadic, seed",
        "from convergence.Reference use Table, guide, positive" + signed,
        f"from convergence.Systems use {axis}, {make}, {p.name}, width",
        "use convergence.TwoSided as E",
        "from convergence.Validation use Certified, certify, time",
        "from reals.Dedekind use ℝ",
        "from reals.Dedekind.Real use ℝ_field",
        "from reals.Field.CompleteField use rat, whole, ◌*◌",
        "from reals.Rational.Rat use computes, ℚ, ◌//◌",
        "from std.List use [], ◌∷◌",
        "from std.Path use refl, ◌≡◌",
    ]
    used = [coords[p.observable]] + [coords[c["witness_index"]] for c in comparisons]
    used += [coords[c["first"]["index"]] for c in comparisons if c["first"]]
    imports.extend(axis_imports(" ".join(used)))

    def literal(value):
        return f"({'negative' if value < 0 else 'positive'} {abs(ticks(value))})"

    # Chunk the literal to bound the depth of each AnTT declaration.
    defs = []
    end = "[]"
    for j in reversed(range(0, count + 1, 24)):
        chunk = data.states[j : j + 24]
        rows = [make + " " + " ".join(map(literal, row)) for row in chunk]
        body = " ∷\n  ".join(rows + [end])
        end = f"rows{j}"
        defs.append(f"abbrev {end} : Table {axis}\n{end} = {body}")
    defs += [
        f"abbrev model : Problem {axis} (Table {axis})\n"
        f"model = guide ({p.name} {power}) (width {power}) rows0",
        "abbrev pad : ℚ\npad = 1 // 100",
    ]
    lo, hi, checkpoint = crossing
    a = min(count - 1, lo * 2**power // EVENT_SCALE)
    b = min(count - 1, hi * 2**power // EVENT_SCALE)
    defs += [
        f"abbrev coordinate : {axis}\ncoordinate = {coords[p.observable]}",
        f"abbrev guard : Guard {axis}\nguard = above (model.field coordinate) (1 // 4)",
    ]
    defs.extend(blocks(data, {0, checkpoint, count}, 16, "guard"))
    defs += [
        f"abbrev pub bound : ℚ\nbound = dyadic {ticks(data.radii[-1])}",
        f"pub reference : Certified model pad {count} bound\nunfolding computes\n"
        f"reference = certify model pad tt guard at{count}",
    ]
    defs += event_declarations(
        p,
        data,
        count,
        a,
        b,
        checkpoint,
        f"{lo} // {EVENT_SCALE}",
        f"{hi} // {EVENT_SCALE}",
        "reference",
    )
    epsilon = rational(TARGET)
    for row in comparisons:
        k, n, m = row["power"], row["steps"], row["stride"]
        d = f"(dyadic {row['gap_ticks']})"
        j, i = row["witness_step"], coords[row["witness_index"]]
        args = f"({p.name} {k}) pad {n}"
        defs.append(
            f"align{k} : rat {{R = ℝ}} (width {k}) ≡ whole {m} * rat (width {power})\n"
            f"align{k} = ring (reify atom) unfold alike in tt\n\n"
            f"pub error{k} : E.Evidence {args} {d} bound {j} {i}\n"
            f"unfolding val computes\n"
            f"error{k} = E.certify {args} model {m} tt "
            f"align{k} reference {d} {j} {i} "
            f"omega (λ h. absurd h) tt tt"
        )
        r = data.radii[-1]
        if row["verdict"] == "meets":
            defs.append(
                f"pub meets{k} : E.Meets {args} {epsilon}\nunfolding computes\n"
                f"meets{k} = E.accept {args} error{k} {epsilon} tt"
            )
        elif row["verdict"] == "exceeds":
            defs.append(
                f"pub exceeds{k} : E.Exceeds {args} {epsilon} {j} {i}\nunfolding computes\n"
                f"exceeds{k} = E.reject {args} error{k} {epsilon} (λ h. absurd h)"
            )
            failure = row["first"]
            step, axis_name = failure["step"], coords[failure["index"]]
            prior = f"(dyadic {failure['prior_ticks']})"
            value = f"(dyadic {failure['gap_ticks']})"
            defs.append(
                f"pub first{k} : E.First {args} {epsilon} {step} {axis_name}\n"
                f"unfolding val computes\n"
                f"first{k} = E.first {args} model {m} tt align{k} reference "
                f"{epsilon} {prior} {value} {step-1} {axis_name} omega tt tt tt tt (λ h. absurd h)"
            )
            if p.name == "duffing":
                x = row["endpoint_gap_ticks"]
                if Fraction(x, SCALE) - r <= TARGET:
                    raise ValueError(f"unresolved displacement at k={k}")
                defs.append(
                    f"pub displacement{k} : E.Exceeds {args} {epsilon} {n} none\n"
                    f"unfolding val computes\n"
                    f"displacement{k} = E.refute {args} model {m} tt align{k} reference "
                    f"{epsilon} (dyadic {x}) {n} none omega tt tt (λ h. absurd h)"
                )
        else:
            raise ValueError(f"cannot decide tolerance for {p.name} k={k}")
    maximum = "(M.more M.two)" if axis == "Three" else "(M.more (M.more M.two))"
    for coarse, fine in zip(comparisons, comparisons[1:]):
        k, n = coarse["power"], coarse["steps"]
        args = (
            f"{maximum} pad ({p.name} {k}) {n} ({p.name} {k+1}) {2*n} "
            f"{rational(RATIO_LOW)} {rational(RATIO_HIGH)}"
        )
        defs.append(
            f"pub ratio{k} : M.Ratio {args}\nunfolding computes\n"
            f"ratio{k} = M.compare {args} error{k} error{k+1} tt tt tt tt"
        )
    return "\n".join(imports) + "\n\n" + "\n\n".join(defs) + "\n"


def proposal(p):
    power, guide = auxiliary(p)
    rows = list(comparison(p, power, guide))
    crossing = bracket(p, power, guide, EVENT_SCALE)
    return {
        "problem": p.name,
        "power": power,
        "steps": len(guide.curves),
        "radius_ticks": ticks(guide.radii[-1]),
        "grids": rows,
        "bracket": [*crossing[:2], EVENT_SCALE],
        "event_prefix": crossing[2],
        "event_radius_ticks": ticks(guide.radii[crossing[2]]),
    }, render(p, power, guide, rows, crossing)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument(
        "--emit", type=Path, help="also save the AnTT modules for inspection"
    )
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    results = {
        "machine": machine(),
        "repeats": args.repeats,
        "step_limit": LIMIT,
        "digits": DIGITS,
        "order": ORDER,
        "extra": EXTRA,
        "target": str(TARGET),
        "ratio": [str(RATIO_LOW), str(RATIO_HIGH)],
        "guides": [],
    }
    with tempfile.TemporaryDirectory() as work:
        file = project(Path(work))
        for p in PROBLEMS:
            proposals = []
            for _ in range(args.repeats):
                start = time.perf_counter_ns()
                row, source = proposal(p)
                proposals.append(time.perf_counter_ns() - start)
            row["proposal_ns"] = proposals
            if args.emit:
                args.emit.mkdir(parents=True, exist_ok=True)
                (args.emit / f"{p.name}.antt").write_text(source)
            print(p.name, "checking", row["steps"], "guide steps", flush=True)
            row["check"] = run_check(file, source, args.repeats)
            results["guides"].append(row)
            print(
                p.name,
                "proved",
                len(row["grids"]),
                "two-sided error intervals",
                flush=True,
            )
            tmp = args.out.with_suffix(".tmp")
            tmp.write_text(json.dumps(results, indent=2) + "\n")
            tmp.replace(args.out)


if __name__ == "__main__":
    main()
