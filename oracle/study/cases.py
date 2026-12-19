"""Inputs common to the solver study. All 201 outputs are archived."""

from dataclasses import replace
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from certificate import HERE, digest
from model import Model

OUT = HERE / "study/results"
EXAMPLES = HERE / "examples"
NAMES = ("top", "lorenz", "duffing")
# One half of the largest spacing on each grid, based on the
# maximum binade of the exact solution coordinates.
SCALE = {"top": 54, "lorenz": 51, "duffing": 53}


def benchmarks():
    for name in NAMES:
        p = Model.load(EXAMPLES / (name + ".json"))
        for label, target in [
            ("standard", Q(1, 10**9)),
            ("tight", Q(1, 10**13)),
            ("rounding", Q(1, 2 ** SCALE[name])),
        ]:
            yield name, label, replace(p, atol=target)


def traces(out=OUT, names=NAMES, count=67):
    raw = gzip.decompress((out / "traces.f64.gz").read_bytes())
    index = json.loads((out / "traces.json").read_text())
    result = {name: {} for name in names}
    offset = 0
    for row in index["outputs"]:
        data = raw[offset : offset + row["bytes"]]
        offset += row["bytes"]
        name, solver = row["problem"], row["solver"]
        if digest(data) != row["sha256"] or solver in result[name]:
            raise ValueError(f"unexpected sample data for {name} {solver}")
        result[name][solver] = data
    if len(raw) != offset or any(len(group) != count for group in result.values()):
        raise ValueError("incomplete or extended archive")
    return result


def floats(data):
    return [x for (x,) in struct.iter_unpack("<d", data)]


def physical():
    p = Model.load(EXAMPLES / "duffing.json")
    return (
        "duffing",
        "physical",
        replace(p, atol=Q(1, 2 ** SCALE["duffing"]), observe=(0, 1)),
    )


def select(p, row):
    step = len(p.variables)
    return [v for k, v in enumerate(row) if k % step in p.observe]


def project(p, blob):
    if p.observe == tuple(range(len(p.variables))):
        return blob
    if tuple(sorted(p.observe)) != p.observe:
        raise ValueError("study data must use the canonical column order")
    return b"".join(select(p, [blob[i : i + 8] for i in range(0, len(blob), 8)]))
