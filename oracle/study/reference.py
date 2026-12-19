"""Independent exact-arithmetic baselines on recorded trajectory data."""

from fractions import Fraction as Q
import gzip
import json
from statistics import median

from cases import HERE, OUT, floats


def mp_data(name, out=OUT):
    path = out / (name + ".mp.gz")
    box, times = parse_mp(path)
    if len(times) != 9 or min(times) <= 0:
        raise ValueError("missing CAPD-MP timings")
    return box, median(times)


def parse_mp(path):
    box, times = [], []
    raw = gzip.decompress(path.read_bytes())
    for line in raw.decode("ascii").splitlines():
        tag, *items = line.split()
        if tag == "interval":
            m, e, n, f = map(int, items)
            lo, hi = Q(m) * Q(2) ** e, Q(n) * Q(2) ** f
            if lo > hi:
                raise ValueError(f"{path} has a reversed MP interval")
            box.append((lo, hi))
        elif tag == "ns":
            times.append(int(items[0]))
        else:
            raise ValueError("unrecognized CAPD-MP output")
    return box, times


def double_data(name, p):
    path = HERE.parent / "experiments/results/grids.json.gz"
    grids = json.loads(gzip.decompress(path.read_bytes()))
    k = p.h.denominator.bit_length() - 1
    if p.h != Q(1, 2**k):
        raise ValueError("expected dyadic mesh")
    counted = grids[f"{name}-{k}"]["states"]
    boxes = []
    rattle = []
    for words, row in counted:
        rattle.extend(words)
        numbers = iter(map(lambda v: Q(float.fromhex(v)), row))
        boxes.extend(zip(numbers, numbers, strict=True))
    return boxes, rattle


def errors(group):
    return {solver: list(map(Q, floats(data))) for solver, data in group.items()}


def nearest(mp):
    points = []
    for lo, hi in mp:
        if float(lo) != float(hi):
            raise ValueError("the MP interval straddles a rounding boundary")
        points.append(Q(float(lo)))
    return points


def intervals(x, bounds, tol):
    # A fail anywhere refutes the trace, even if an earlier sample remains unknown.
    # Return the first *proved* failure and the number and first location of doubts.
    first = None
    doubt = None
    count = 0
    for i, (v, (low, high)) in enumerate(zip(x, bounds, strict=True)):
        if v + tol < low or high < v - tol:
            if first is None:
                first = i
        elif v + tol < high or low < v - tol:
            count += 1
            if doubt is None:
                doubt = i
    return first, doubt, count


def first(x, points, tol, dim=1, keep=1):
    return next(
        (
            i
            for i, (v, y) in enumerate(zip(x, points, strict=True))
            if i % dim < keep and abs(v - y) > tol
        ),
        None,
    )
