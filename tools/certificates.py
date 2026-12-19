"""Generate checked polynomial trace and event examples.

The hints are block radii, optional states and two decimal times.
AnTT recomputes every transition and checks every inequality.
"""

import argparse
from fractions import Fraction
import math
from pathlib import Path
import subprocess
import tempfile

from tableau import ROOT, antt
from witnesses import DUFFING, PROBLEMS, SCALE, bracket, trace

TARGET = ROOT / "analysis" / "src"
DENOMINATOR = 10**12
NAMES = {"top": "TopTrace", "lorenz": "LorenzTrace", "duffing": "DuffingTrace"}


def ticks(radius):
    q = radius * SCALE
    if q.denominator != 1:
        raise ValueError(f"not a multiple of 2^-80: {q}")
    return q.numerator


def endpoint(data, j):
    return f"(dyadic {ticks(data.radii[j])})" if j else "(seed model)"


def blocks(data, cuts, block, check):
    certs = []

    def r(j):
        return endpoint(data, j)

    args = f"model pad {check}"
    certs.append(
        f"at0 : Through {args} 0 (seed model)\nunfolding val computes\nat0 = begin {args} tt"
    )
    boundaries = sorted(cuts)
    for lower, upper in zip(boundaries, boundaries[1:]):
        for left in range(lower, upper, block):
            right = min(upper, left + block)
            last = right - left - 1
            certs.append(
                f"block{left} : Block {args} {left} {r(left)} {last} {r(right)}\n"
                f"unfolding val computes\nblock{left} = (tt, refl)"
            )
            certs.append(
                f"at{right} : Through {args} {right} {r(right)}\n"
                f"at{right} = join {args} {left} {r(left)} at{left} {last} {r(right)} block{left}"
            )

    return certs


def float_literal(value):
    """Match the canonical binary64 significand and preserve the sign of zero."""
    mantissa, denominator = abs(value).as_integer_ratio()
    exponent = 1 - denominator.bit_length()
    if mantissa:
        power = (mantissa & -mantissa).bit_length() - 1
        mantissa >>= power
        exponent += power
    sign = "true" if math.copysign(1, value) < 0 else "false"
    tag = f"negsuc {-1 - exponent}" if exponent < 0 else f"pos {exponent}"
    return f"fin {sign} {mantissa} ({tag})"


def checkpoints(data, cuts, block, check, state, imports):
    """The validator checks both the state and radius at each checkpoint."""
    args = f"model pad {check}"
    certs = [
        f"mark0 : Mark {args} 0 model.start (seed model)\n"
        f"unfolding val computes\nmark0 = start {args} tt"
    ]
    imports.remove("from convergence.Blocks use Block, Through, begin, join")
    imports.extend(
        [
            "from RattleIeee.Float use fin",
            "from convergence.Blocks use Through",
            "from convergence.Checkpoints use Chunk, Mark, link, start",
        ]
    )
    old = "model.start"
    signs, exponents = set(), set()
    boundaries = sorted(cuts)
    for lower, upper in zip(boundaries, boundaries[1:]):
        for left in range(lower, upper, block):
            right = min(upper, left + block)
            last = right - left - 1
            q, r = endpoint(data, left), endpoint(data, right)
            values = list(map(float_literal, data.states[right]))
            for value in values:
                signs.add(value.split()[1])
                exponents.add(value.split("(")[1].split()[0])
            nxt = f"state{right}"
            certs.append(f"abbrev {nxt} : {state}\n{nxt} = (" + ", ".join(values) + ")")
            certs.append(
                f"block{left} : Chunk {args} {old} {q} {last} {nxt} {r}\n"
                f"unfolding val computes\nblock{left} = (tt, refl)"
            )
            certs.append(
                f"mark{right} : Mark {args} {right} {nxt} {r}\n"
                f"mark{right} = link {args} {left} {old} {q} mark{left} {last} {nxt} {r} block{left}"
            )
            if right in cuts:
                certs.append(
                    f"at{right} : Through {args} {right} {r}\nat{right} = mark{right}.0"
                )
            old = nxt
    if "from std.Bool use false" in imports:
        imports.remove("from std.Bool use false")
        signs.add("false")
    imports.append("from std.Bool use " + ", ".join(sorted(signs)))
    imports.append("from RattleIntegers.Integer use " + ", ".join(sorted(exponents)))
    return certs


def event_declarations(p, data, n, a, b, checkpoint, lo_expr, hi_expr, proof):
    return [
        f"abbrev pub lo : ℚ\nlo = {lo_expr}",
        f"abbrev pub hi : ℚ\nhi = {hi_expr}",
        f"pub event : Event ({proof}.exact.path coordinate) (time model pad {n}) "
        f"({p.threshold} // 1) lo hi\nunfolding val computes\n"
        f"event = crossing model pad coordinate {proof} tt (1 // 4) at{n}.0 "
        f"(λ h. absurd h) ({p.threshold} // 1) {a} lo {b} hi "
        f"{checkpoint} {endpoint(data, checkpoint)} omega omega omega at{checkpoint}.1 tt",
    ]


def render(
    p,
    k,
    data,
    *,
    event=True,
    block=16,
    library=False,
    denominator=DENOMINATOR,
    tolerance=None,
    states=False,
):
    n = len(data.curves)
    if tolerance is not None and (event or library or n < 2):
        raise ValueError(
            "A horizon check requires a separate trace with two or more steps"
        )
    axis, state, coordinate = {
        "top": ("Three", "Spin", "some false"),
        "lorenz": ("Three", "State", "some false"),
        "duffing": ("Four", "State", "none"),
    }[p.name]
    imports = [
        "from RattleFloats.Value use val",
        "from convergence.Blocks use Block, Through, begin, join",
        "from convergence.Reconstruction use Problem, dyadic, seed",
        f"from convergence.Systems use {axis}, {p.name}",
        "from convergence.Validation use Certified, certify",
        f"from lab.{p.name.title()} use {state}",
        "from reals.Rational.Rat use computes, ℚ, ◌//◌",
        "from std.Path use refl",
    ]
    defs = [
        f"abbrev pub model : Problem {axis} {state}\nmodel = {p.name} {k}",
        "abbrev pub pad : ℚ\npad = 1 // 100",
    ]
    certs = []
    cuts = {0, n}
    if tolerance is not None:
        cuts.add(n - 1)
        imports = [line for line in imports if "convergence.Validation" not in line]
        imports.append("from convergence.Horizon use Last, last")
    if event:
        if min(data.minimum) < Fraction(1, 4):
            raise ValueError(
                "A derivative below the requested threshold needs a different guard"
            )
        lo, hi, checkpoint = bracket(p, k, data, denominator)
        a = min(n - 1, lo * 2**k // denominator)
        b = min(n - 1, hi * 2**k // denominator)
        cuts.add(checkpoint)
        if library:
            imports.append(f"from lab.{p.name.title()} use window")
            spec = ROOT / "lab" / "specs" / (p.name.title() + ".antt")
            if f"window = ({lo}, {hi}, {denominator})" not in spec.read_text():
                raise ValueError(f"{spec} disagrees with event proposal")
        lo_expr = "window.0 // window.2" if library else f"{lo} // {denominator}"
        hi_expr = "window.1 // window.2" if library else f"{hi} // {denominator}"
        imports.extend(
            [
                "from convergence.Blocks use Guard",
                "from convergence.Crossing use Event, crossing",
                "from convergence.Observations use above",
                "from convergence.Validation use time",
                "from std.Option use " + ("none" if p == DUFFING else "some"),
            ]
        )
        if p != DUFFING:
            imports.append("from std.Bool use false")
        defs.extend(
            [
                f"abbrev pub coordinate : {axis}\ncoordinate = {coordinate}",
                "abbrev pub guard : Guard "
                + axis
                + "\nguard = above (model.field coordinate) (1 // 4)",
            ]
        )
        check = "guard"
    else:
        imports.append("from convergence.Blocks use always")
        check = "always"

    if states:
        certs.extend(checkpoints(data, cuts, block, check, state, imports))
    else:
        certs.extend(blocks(data, cuts, block, check))

    def r(j):
        return endpoint(data, j)

    if tolerance is not None:
        limit = f"({tolerance.numerator} // {tolerance.denominator})"
        certs.append(
            f"pub horizon : Last model pad {limit} {n-1} {r(n-1)}\nunfolding computes\n"
            f"horizon = last model pad {limit} tt {n-1} {r(n-1)} {r(n)} "
            f"at{n-1} at{n} tt (λ h. absurd h)"
        )
    else:
        certs.extend(
            [
                f"abbrev pub bound : ℚ\nbound = {r(n)}",
                f"pub certified : Certified model pad {n} bound\nunfolding computes\n"
                f"certified = certify model pad tt {check} at{n}",
            ]
        )
    if event:
        certs.extend(
            event_declarations(
                p, data, n, a, b, checkpoint, lo_expr, hi_expr, "certified"
            )
        )
    header = "-- Generated by tools/certificates.py. Every block includes its final radius check.\n"
    return header + "\n".join(imports) + "\n\n" + "\n\n".join(defs + certs) + "\n"


def materialize(check=False):
    with tempfile.TemporaryDirectory(dir=TARGET.parent) as work:
        for p in PROBLEMS:
            k = p.power
            n = int(p.end * 2**k)
            data = trace(p, k, n)
            if len(data.curves) != n:
                raise ValueError("Requested grid could not be covered")
            name = NAMES[p.name] + ".antt"
            path = Path(work) / name
            path.write_text(render(p, k, data, library=True, states=True))
            subprocess.run([antt(), "fmt", path], check=True)
            out = TARGET / name
            if check:
                if not out.exists() or path.read_bytes() != out.read_bytes():
                    raise SystemExit(
                        f"Regenerate {name} with python3 -B tools/certificates.py"
                    )
            else:
                out.write_bytes(path.read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    materialize(parser.parse_args().check)
