"""Untrusted hints for the polynomial ODE certificates.

All quantities used in a proof are recomputed by AnTT, including the
binary64 trajectory. The Python arithmetic only finds candidate block
boundaries and event windows. There is no reference solution here.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
import math
from math import prod

SCALE = 2**80
PAD = Q(1, 100)


@dataclass(frozen=True)
class Problem:
    name: str
    initial: tuple
    # In each row a term is (rational coefficient, *coordinate indices).
    field: tuple
    end: Q
    observable: int
    threshold: int
    power: int


TOP = Problem(
    "top",
    (Q(3, 5), Q(-4, 5), Q(3, 5)),
    (((-1, 1, 2),), ((1, 2, 0),), ((-1, 0, 1),)),
    Q(2),
    1,
    0,
    6,
)
LORENZ = Problem(
    "lorenz",
    (1, 1, 1),
    (
        ((10, 1), (-10, 0)),
        ((28, 0), (-1, 1), (-1, 0, 2)),
        ((1, 0, 1), (Q(-8, 3), 2)),
    ),
    Q(1, 8),
    1,
    3,
    10,
)
DUFFING = Problem(
    "duffing",
    (-1, 1, 1, 0),
    (
        ((1, 1),),
        ((1, 0), (-1, 0, 0, 0), (Q(-1, 5), 1), (Q(3, 10), 2)),
        ((Q(-6, 5), 3),),
        ((Q(6, 5), 2),),
    ),
    Q(5, 4),
    0,
    0,
    6,
)
PROBLEMS = TOP, LORENZ, DUFFING


def increment(p, h, state):
    # Same parenthesization as the Rattle half-step, including rounded beta.
    if p == TOP:
        x, y, z = state
        return -h * (y * z), h * (z * x), -h * (x * y)
    if p == LORENZ:
        x, y, z = state
        return (
            h * (10.0 * (y - x)),
            h * ((28.0 * x - y) - x * z),
            h * (x * y - (8.0 / 3.0) * z),
        )
    if p == DUFFING:
        x, v, c, s = state
        dv = ((x - (x * x) * x) - 0.2 * v) + 0.3 * c
        return h * v, h * dv, h * (-1.2 * s), h * (1.2 * c)
    raise ValueError(p)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def advance(p, h, x):
    half = float(h) / 2
    a = increment(p, half, x)
    b = increment(p, half, add(x, a))
    c = increment(p, half, add(x, b))
    d = increment(p, half, add(x, add(c, c)))
    mid = add(b, c)
    total = add(add(a, d), add(mid, mid))
    return add(x, tuple(t / 3.0 for t in total))


def convolution(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def expand(row, curves):
    out = [0]
    for coeff, *indices in row:
        term = [coeff]
        for j in indices:
            term = convolution(term, curves[j])
        out.extend([0] * (len(term) - len(out)))
        for j, x in enumerate(term):
            out[j] += x
    return out


def evaluate(curve, u):
    result = 0
    for a in reversed(curve):
        result = a + u * result
    return result


def fit(p, h, x, y):
    curves = [[Q(a)] for a in x]
    for j in range(5):
        derivatives = [expand(row, curves) for row in p.field]
        for curve, d in zip(curves, derivatives, strict=True):
            raw = h * (d[j] if j < len(d) else 0) / (j + 1)
            curve.append(Q(int(raw * SCALE), SCALE))
    for curve, end in zip(curves, y, strict=True):
        curve[1] = Q(end) - curve[0] - sum(curve[2:])
    return curves


def lip(row, box):
    return sum(
        abs(c)
        * sum(prod(box[j] for m, j in enumerate(ix) if m != k) for k in range(len(ix)))
        for c, *ix in row
    )


def defect(h, curve, rhs):
    diff = [h * v for v in rhs]
    diff.extend([0] * (len(curve) - 1 - len(diff)))
    for k in range(1, len(curve)):
        diff[k - 1] -= k * curve[k]
    return sum(map(abs, diff))


def up(q):
    return Q(int(q * SCALE) + 1, SCALE)


@dataclass
class Trace:
    states: list
    radii: list
    curves: list
    minimum: list
    defects: list
    rates: list


def trace(p, k, n, pad=PAD, *, points=None):
    h = Q(1, 2**k)
    if points is not None and len(points) != n + 1:
        raise ValueError("An auxiliary trace must include both endpoints")
    x = tuple(map(float, p.initial)) if points is None else points[0]
    seed = up(max(abs(Q(t) - a) for t, a in zip(x, p.initial, strict=True)))
    output = Trace([x], [seed], [], [], [], [])
    for j in range(n):
        y = advance(p, h, x) if points is None else points[j + 1]
        if not all(map(math.isfinite, y)):
            raise ValueError("nonfinite state")
        curves = fit(p, h, x, y)
        rhs = [expand(row, curves) for row in p.field]
        box = [sum(map(abs, c)) + pad for c in curves]
        rates = [h * lip(row, box) for row in p.field]
        ds = [defect(h, c, f) for c, f in zip(curves, rhs, strict=True)]
        if max(rates) > Q(1, 2):
            raise ValueError("Picard contraction check failed")
        a = output.radii[-1]
        r = max(up((a + d) / (1 - rate)) for d, rate in zip(ds, rates, strict=True))
        obs = rhs[p.observable]
        tube = [sum(map(abs, c)) + r for c in curves]
        minimum = obs[0] - sum(map(abs, obs[1:])) - r * lip(p.field[p.observable], tube)
        output.states.append(y)
        output.radii.append(r)
        output.curves.append(curves)
        output.minimum.append(minimum)
        output.defects.append(max(ds))
        output.rates.append(max(rates))
        x = y
        if r > pad:
            break
    return output


def bracket(p, k, data, denominator, end=None):
    """Propose two decimal times and an upper bound on the relevant radius."""
    steps = len(data.curves)
    r = data.radii[-1 if end is None else end]

    def value(j):
        t = Q(j * 2**k, denominator)
        cell = min(int(t), steps - 1)
        return evaluate(data.curves[cell][p.observable], t - cell) - p.threshold

    def last_below(threshold, strict):
        a, b = 0, steps * denominator // 2**k
        if value(a) >= threshold or value(b) <= threshold:
            raise ValueError("Cannot bracket a strict crossing")
        while b - a > 1:
            j = (a + b) // 2
            y = value(j)
            if y < threshold or (y == threshold and not strict):
                a = j
            else:
                b = j
        return a

    lo = last_below(-r, False)
    hi = last_below(r, True) + 1
    if not (value(lo) <= -r and r <= value(hi)):
        raise ValueError("Invalid event proposal")
    bound = min(hi * 2**k // denominator + 1, steps)
    if end is None and bound != steps:
        return bracket(p, k, data, denominator, bound)
    return lo, hi, end or steps
