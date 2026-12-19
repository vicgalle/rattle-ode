"""Turn the recorded IEEE words into literal inputs to AnTT proofs."""

import gzip
import json

from accuracy import TARGET, axes, axis_imports, rational
from measure import sha


def recordings(folder):
    archive = folder / "grids.json.gz"
    measured = json.loads((folder / "measurements.json").read_text())
    if sha(archive) != measured["grids_sha256"]:
        raise ValueError("the recording digest has changed")
    return json.loads(gzip.decompress(archive.read_bytes()))


def render(p, k, n, raw, evidence=None):
    """Emit the measured integers verbatim, without a Python float conversion."""
    words = [row[0] for row in raw[f"{p.name}-{k}"]["states"]]
    if len(words) != n + 1 or any(
        len(row) != len(p.initial)
        or any(type(a) is not int or not 0 <= a < (1 << 64) for a in row)
        for row in words
    ):
        raise ValueError("malformed binary64 recording")
    kind, encode = ("Triple", "three") if len(p.initial) == 3 else ("Quad", "four")
    imports = [
        "use convergence.Recording as R",
        f"from convergence.Systems use {p.name}",
        "from std.List use List, [], ◌∷◌",
        "from std.Path use refl",
    ]
    defs = []
    end = "[]"
    for j in reversed(range(0, n + 1, 32)):
        chunk = ["(" + ", ".join(map(str, row)) + ")" for row in words[j : j + 32]]
        body = " ∷\n  ".join(chunk + [end])
        end = f"rows{j}"
        defs.append(f"abbrev pub {end} : List R.{kind}\n{end} = {body}")
    args = f"({p.name} {k}) R.{encode} R.read_{encode} {n} rows0"
    defs.append(f"pub matches : R.Matches {args}\nmatches = (refl, refl)")
    if evidence is not None:
        failure = evidence["first"]
        imports += [
            "from convergence.Reconstruction use dyadic",
            "use convergence.TwoSided as E",
            "from reals.Rational.Rat use ◌//◌" + ("" if failure else ", computes"),
            f"from trial.Accuracy{p.name.title()} use bound, error{k}"
            + (f", first{k}" if failure else ""),
        ]
        coords = axes(p)
        axis = coords[evidence["witness_index"]]
        first_axis = coords[failure["index"]] if failure else ""
        imports.extend(axis_imports(axis + " " + first_axis))
        stored = f"(R.stored {args}) (1 // 100) {n}"
        defs.append(
            f"pub observed : E.Evidence {stored} "
            f"(dyadic {evidence['gap_ticks']}) bound {evidence['witness_step']} {axis}\n"
            f"observed = R.transfer {args} (1 // 100) matches error{k}"
        )
        if failure:
            defs.append(
                f"pub decision : E.First {stored} {rational(TARGET)} {failure['step']} {first_axis}\n"
                f"decision = R.earliest {args} (1 // 100) matches first{k}"
            )
        else:
            defs.append(
                f"pub decision : E.Meets {stored} {rational(TARGET)}\nunfolding computes\n"
                f"decision = E.accept {stored} observed {rational(TARGET)} tt"
            )
    return "\n".join(imports) + "\n\n" + "\n\n".join(defs) + "\n"
