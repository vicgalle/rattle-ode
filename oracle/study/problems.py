"""Definition of the extended test set. Preserve the grids on refusal."""

from fractions import Fraction as Q
import json
from pathlib import Path
import tempfile

from cases import EXAMPLES, NAMES
from model import Model

# The first five models are also used as CLI examples.
PRIMARY = (*NAMES, "logistic", "predator")


def brusselator(nodes=10):
    names = [f"{symbol}{i}" for symbol in ("u", "v") for i in range(nodes)]
    initial = [str(1 + Q((-1) ** i, i + 8)) for i in range(nodes)] + [3] * nodes
    field = []
    for symbol in ("u", "v"):
        for i in range(nodes):
            left = f"{symbol}{(i-1)%nodes}"
            center = f"{symbol}{i}"
            right = f"{symbol}{(i+1)%nodes}"
            term = f"u{i}**2*v{i}"
            reaction = f"1+{term}-4*u{i}" if symbol == "u" else f"3*u{i}-{term}"
            field.append(f"{reaction}+{left}-2*{center}+{right}")
    return names, initial, field, 128, 128


ADDITIONAL = {
    "vdp": (["x", "v"], [2, 0], ["v", "1000*(1-x**2)*v-x"], 65536, 256),
    "robertson": (
        ["a", "b", "c"],
        [1, 0, 0],
        ["-a/25+10000*b*c", "a/25-10000*b*c-30000000*b**2", "30000000*b**2"],
        65536,
        256,
    ),
    "sir": (
        ["s", "i", "r"],
        ["999/1000", "1/1000", 0],
        ["-3*s*i/10", "3*s*i/10-i/10", "i/10"],
        16,
        256,
    ),
    "kepler": (
        ["x", "y", "u", "v", "q"],
        ["2/5", 0, 0, 2, "5/2"],
        ["u", "v", "-q**3*x", "-q**3*y", "-q**3*(x*u+y*v)"],
        1024,
        256,
    ),
    "pendulum": (["s", "c", "v"], ["3/5", "4/5", 0], ["c*v", "-s*v", "-s"], 64, 256),
    "henon": (
        ["x", "y", "u", "v"],
        [0, "1/10", "2/5", "1/5"],
        ["u", "v", "-x-2*x*y", "-y-x**2+y**2"],
        64,
        256,
    ),
    "brusselator": brusselator(),
}
SUITE = (*PRIMARY, *ADDITIONAL)
ORDERS = ((8, 96), (12, 144), (16, 192), (20, 224))
RATIOS = (-2, -1, 0, 1, 2, 3, 4, 8, 12, 16, 24, 32)


def source(name):
    if name in PRIMARY:
        return json.loads((EXAMPLES / (name + ".json")).read_text())
    variables, initial, field, divisor, n = ADDITIONAL[name]
    return {
        "variables": variables,
        "initial": initial,
        "field": field,
        "step": f"1/{divisor}",
        "steps": n,
        "atol": "1e-9",
    }


def model(name):
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "problem.json"
        path.write_text(json.dumps(source(name)))
        return Model.load(path)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=SUITE)
    args = parser.parse_args()
    print(json.dumps(source(args.name), indent=2))
