"""Emit a closed AnTT theorem for the exact table bytes and a polynomial IVP."""

import hashlib
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from tableau import antt

HERE = Path(__file__).resolve().parent

LIMIT = 500_000_000


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def manifest(folder):
    theory = HERE / "theory"
    mounts = json.loads((theory / "antt-project.json").read_text())["mounts"]
    mounts["conformance"] = "."
    paths = {
        name: os.path.relpath((theory / path).resolve(), folder.resolve())
        for name, path in mounts.items()
    }
    (folder / "antt-project.json").write_text(
        json.dumps(
            {"name": "benchmark", "mounts": paths, "native-extensions": ["nat"]},
            indent=2,
        )
        + "\n"
    )
    (folder / "src").mkdir(exist_ok=True)
    return folder / "src/Lib.antt"


def q(x):
    lit = f"({abs(x.numerator)} // {x.denominator})"
    return f"(neg {lit})" if x < 0 else lit


def coordinates(n):
    if n == 1:
        return "Unit {0}", "single", ["tt"]
    ty = "Bool"
    axes = "two"
    names = ["false", "true"]
    for _ in range(2, n):
        ty = f"Option ({ty})"
        axes = f"more ({axes})"
        names = ["none", *(f"(some {x})" for x in names)]
    return ty, axes, names


def equation(row, names):
    terms = []
    for c, *indices in row:
        factors = ["lit " + q(c)] + ["var " + names[i] for i in indices]
        terms.append("(" + " ⊗ ".join(factors) + ")")
    return "(" + " ⊕ ".join(terms) + ")"


def vector(values):
    return "(vec " + " ".join(values) + ")"


def render(p, proposal, blob, bits):
    """The numerical payload is read back from disk, including both cuts."""
    if len(blob) % 16:
        raise ValueError("truncated window table")
    windows = list(struct.iter_unpack("<QQ", blob))
    if not windows:
        raise ValueError("empty window table")
    n = len(p.variables)
    ty, axes, names = coordinates(n)
    args = " ".join(f"x{i}" for i in range(n))
    imports = [
        "from RattleFloats.Value use val",
        "from conformance.Compile use Benchmark, Oracle, Through, begin, issue, step",
        "from conformance.Encoding use Table",
        "from convergence.PowerSeries use Poly",
        "from native.List use get_or",
        "from std.List use [], ◌∷◌",
    ]
    if n == 1:
        imports.append("from conformance.Columns use single")
    else:
        imports += [
            "from std.Bool use Bool, false, true",
            "from convergence.Systems use two" + (", more" if n > 2 else ""),
        ]
    if n > 2:
        imports.append("from std.Option use Option, none, some")
    pre = [
        f"abbrev pub Axis : Type 0\nAxis = {ty}",
        "abbrev vec : {A : Type 0} → "
        + "A → " * n
        + "Axis → A\n"
        + "\n".join(f"vec {args} {i} = x{j}" for j, i in enumerate(names)),
    ]
    coords = ", ".join(names[i] for i in p.observe)
    pre.append(f"""-- State in order: {', '.join(p.variables)}
-- Reported columns: {', '.join(p.variables[i] for i in p.observe)}
abbrev pub problem : Benchmark Axis
unfolding computes
problem = record {{
  model = record {{
    axes = {axes};
    field = {vector(equation(row,names) for row in p.field)};
    initial = {vector(map(q,p.initial))};
    h = {q(p.h)};
    ready = tt;
  }};
  cols = {len(p.observe)};
  positive = omega;
  channel = λ i. get_or [ {coords} ] i {names[p.observe[0]]};
  absolute = {q(p.atol)};
  relative = {q(p.rtol)};
}}""")
    # Keep each list literal short, so checking depth is independent of its length.
    tail = "[]"
    for j in reversed(range(0, len(windows), 32)):
        chunk = [f"({a}, {b})" for a, b in windows[j : j + 32]]
        name = f"bounds{j}"
        pre.append(f"abbrev {name} : Table\n{name} = " + " ∷\n  ".join(chunk + [tail]))
        tail = name
    pre.append(f"abbrev pub table : Table\ntable = {tail}")
    pre.append(
        "past0 : Through problem table 0 problem.model.initial (0 // 1)\nunfolding val computes\npast0 = begin problem table tt"
    )
    scale = 2**bits

    def fixed(x):
        t = x * scale
        if t.denominator != 1:
            raise ValueError("non-dyadic proposal")
        if t < 0:
            return f"(neg ({-int(t)} // {scale}))"
        return f"({int(t)} // {scale})"

    for j, (end, radius, polys) in enumerate(proposal.rows, 1):
        cs = vector(
            "[ " + ", ".join(map(fixed, ls)) + " ]" if ls else "[]" for ls in polys
        )
        pre.append(f"""abbrev x{j} : Axis → ℚ
x{j} = {vector(map(fixed,end))}

abbrev c{j} : Axis → Poly
c{j} = {cs}

past{j} : Through problem table {j} x{j} {fixed(radius)}
unfolding val computes
past{j} = step problem table past{j-1} x{j} {fixed(radius)} c{j} tt tt""")
    pre.append(f"""pub certified : Oracle problem table {p.steps}
unfolding computes
certified = issue problem table past{p.steps} tt""")
    first = next((k for k, (lo, hi) in enumerate(windows) if lo > hi), None)
    if first is None:
        imports.append("from conformance.Feasibility use Attainable, feasible")
        pre.append(f"""pub feasible_grid : Attainable problem table {p.steps} certified
unfolding computes
feasible_grid = feasible problem table {p.steps} certified tt""")
    else:
        imports.append("from conformance.Feasibility use Barrier, first_empty")
        j, i = divmod(first, len(p.observe))
        pre.append(f"""pub first_impossible : Barrier problem table {p.steps} certified {j} {i}
unfolding computes
first_impossible = first_empty problem table {p.steps} certified {j} {i} omega omega tt tt""")
    body = "\n\n".join(pre)
    operations = ["lit"] + [op for op in ("var", "◌⊕◌", "◌⊗◌") if op.strip("◌") in body]
    imports.extend(
        [
            "from convergence.Polynomial use " + ", ".join(operations),
            "from reals.Rational.Rat use computes, ℚ, ◌//◌"
            + (", neg" if "(neg " in body else ""),
        ]
    )
    return (
        "-- Generated ODE benchmark. No candidate simulation enters this proof.\n"
        + "\n".join(imports)
        + "\n\n"
        + body
        + "\n"
    )


def verify(file):
    start = time.perf_counter_ns()
    run = subprocess.run(
        [antt(), "report", "--no-cache", "--step-limit", str(LIMIT), file],
        capture_output=True,
        text=True,
    )
    elapsed = time.perf_counter_ns() - start
    if run.returncode:
        # Keep the more readable kernel diagnostics when a proposal fails.
        command = [antt(), "check", "--no-cache", "--step-limit", str(LIMIT), file]
        details = subprocess.run(command, capture_output=True, text=True)
        raise ValueError(
            "certificate refused by AnTT\n"
            + (details.stdout + details.stderr + run.stderr)[:2000]
        )
    report = json.loads(run.stdout)
    trust = report["trust"]
    if (
        report["verdict"] != "accepted"
        or report["stopped"]
        or report["unused_use"]
        or any(report["holes"].values())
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
        raise ValueError(
            f"incomplete proof or unexpected trust report: {trust}, {report['unused_use']}"
        )
    return elapsed
