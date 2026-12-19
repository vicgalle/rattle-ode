"""Exact benchmark input and untrusted Taylor proposals for the oracle compiler."""

import ast
from dataclasses import dataclass
from fractions import Fraction as Q
import json
import keyword
import math
from pathlib import Path
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from witnesses import defect, expand, lip


def rational(x):
    if type(x) not in (int, str):
        raise ValueError(f"use an integer or quoted rational, not {x!r}")
    return Q(x)


def polynomial(names, expression):
    """Parse arithmetic without executing it. Each term is (coefficient, *axes)."""

    def times(a, b):
        return [(c * d, *left, *right) for c, *left in a for d, *right in b]

    def neg(a):
        return [(-c, *xs) for c, *xs in a]

    def parse(node):
        if isinstance(node, ast.Name) and node.id in names:
            return [(Q(1), names.index(node.id))]
        if isinstance(node, ast.Constant):
            return [(rational(node.value),)]
        if isinstance(node, ast.UnaryOp):
            if isinstance(node.op, ast.USub):
                return neg(parse(node.operand))
            if isinstance(node.op, ast.UAdd):
                return parse(node.operand)
        if isinstance(node, ast.BinOp):
            left = parse(node.left)
            if isinstance(node.op, ast.Pow):
                if (
                    not isinstance(node.right, ast.Constant)
                    or type(node.right.value) is not int
                ):
                    raise ValueError("powers must be nonnegative integer literals")
                value = [(Q(1),)]
                for _ in range(node.right.value):
                    value = times(value, left)
                return value
            right = parse(node.right)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left + neg(right)
            if isinstance(node.op, ast.Mult):
                return times(left, right)
            if isinstance(node.op, ast.Div) and all(len(term) == 1 for term in right):
                return times(left, [(1 / sum(c for (c,) in right),)])
        raise ValueError(
            f"expected a polynomial in {', '.join(names)}, got {expression!r}"
        )

    if not isinstance(expression, str):
        raise ValueError("each equation must be a string")
    return tuple(parse(ast.parse(expression.strip(), mode="eval").body))


@dataclass(frozen=True)
class Model:
    variables: tuple
    initial: tuple
    field: tuple
    h: Q
    steps: int
    atol: Q
    rtol: Q
    observe: tuple

    @classmethod
    def load(cls, spec):
        data = json.loads(Path(spec).read_text())
        required = {"variables", "field", "initial", "step", "steps", "atol"}
        if (
            not isinstance(data, dict)
            or not required <= data.keys()
            or data.keys() - (required | {"observe", "rtol"})
        ):
            raise ValueError(
                "expected variables, field, initial, step, steps, atol and optional rtol and observe"
            )
        var = data["variables"]
        obs = data.get("observe", var)
        if (
            not isinstance(var, list)
            or not var
            or any(
                not isinstance(v, str)
                or not v.isascii()
                or not v.isidentifier()
                or keyword.iskeyword(v)
                for v in var
            )
            or len(set(var)) != len(var)
        ):
            raise ValueError("variable names must be distinct ASCII identifiers")
        if (
            not isinstance(obs, list)
            or not obs
            or any(v not in var for v in obs)
            or len(set(obs)) != len(obs)
        ):
            raise ValueError("observe must name one or more distinct variables")
        if not all(
            isinstance(data[k], list) and len(data[k]) == len(var)
            for k in ("initial", "field")
        ):
            raise ValueError("initial and field must supply one entry per variable")
        n = data["steps"]
        h = rational(data["step"])
        a = rational(data["atol"])
        r = rational(data.get("rtol", 0))
        if type(n) is not int or n < 1 or h <= 0 or a < 0 or r < 0:
            raise ValueError("steps and step must be positive, tolerances nonnegative")
        return cls(
            tuple(var),
            tuple(map(rational, data["initial"])),
            tuple(polynomial(var, f) for f in data["field"]),
            h,
            n,
            a,
            r,
            tuple(var.index(v) for v in obs),
        )

    def rhs(self, time, values):
        """For independent solvers in the examples."""
        return [
            sum(float(c) * math.prod(values[j] for j in indices) for c, *indices in eq)
            for eq in self.field
        ]


class Unresolved(ValueError):
    """There is no certified table at this resolution."""


def truncate(x, scale):
    return Q(int(x * scale), scale)


def taylor(p, x, order, scale):
    """Propose polynomials using truncated Taylor coefficients in unit time.

    Coefficients of each intermediate product are computed incrementally.
    AnTT only needs the residual of the proposed polynomials.
    """
    series = [[v] for v in x]
    # Materialize the multiplication tree of every term once per step.
    nodes = []
    terms = []
    for row in p.field:
        outputs = []
        for c, *indices in row:
            if not indices:
                outputs.append((c, [1] + [0] * order))
                continue
            product = series[indices[0]]
            for i in indices[1:]:
                acc = []
                nodes.append((acc, product, series[i]))
                product = acc
            outputs.append((c, product))
        terms.append(outputs)
    for k in range(order):
        for acc, lhs, rhs in nodes:
            acc.append(sum(lhs[i] * rhs[k - i] for i in range(k + 1)))
        for curve, row in zip(series, terms, strict=True):
            raw = p.h * sum(c * poly[k] for c, poly in row) / (k + 1)
            curve.append(truncate(raw, scale))
    y = tuple(truncate(sum(poly), scale) for poly in series)
    for poly, end in zip(series, y, strict=True):
        poly[1] = end - poly[0] - sum(poly[2:])
    return y, series


def advance(p, x, radius, order, scale, pad=None):
    y, curves = taylor(p, x, order, scale)
    # A little spare room keeps the first proposal cheap. The kernel
    # uses the actual radius, which is checked to fit the proposed box.
    norms = [sum(map(abs, c)) for c in curves]
    # The generous default is excessively pessimistic for trace chemicals.
    # Retry a tight box before deciding that contraction cannot be proved.
    pads = (Q(1, 100), Q(1, 10**10)) if pad is None else (pad,)
    for pad in pads:
        box = [bound + pad for bound in norms]
        rates = [p.h * lip(row, box) for row in p.field]
        if max(rates) <= Q(1, 2):
            break
    if max(rates) > Q(1, 2):
        raise Unresolved("contraction bound above 1/2, use a smaller step")
    defects = [
        defect(p.h, c, expand(f, curves)) for c, f in zip(curves, p.field, strict=True)
    ]
    budget = max(
        (radius + d) / (1 - rate) for d, rate in zip(defects, rates, strict=True)
    )
    b = Q(math.ceil(budget * scale), scale)
    if b > pad:
        raise Unresolved("residual too large, use a smaller step or higher order")
    return y, b, [c[2:] for c in curves]


SIGN = 1 << 63
LAST = 2**64 - 1
MAX_FINITE = sys.float_info.max
LOW = 1 << 52
HIGH = LAST - LOW


def rank(x):
    word = struct.unpack("<Q", struct.pack("<d", x))[0]
    return LAST - word if word >= SIGN else word + SIGN


def value(key):
    return struct.unpack(
        "<d", struct.pack("<Q", key - SIGN if key >= SIGN else LAST - key)
    )[0]


def directed(x, up):
    """ceil or floor in binary64, choosing the outer zero on an exact tie."""
    if not x:
        return SIGN - 1 if up else SIGN
    # The adjacent infinity key marks an empty side of the finite range.
    if x > MAX_FINITE:
        return HIGH + 1 if up else HIGH
    if x < -MAX_FINITE:
        return LOW if up else LOW - 1
    y = float(x)
    if y < x if up else y > x:
        y = math.nextafter(y, math.inf if up else -math.inf)
    return rank(y)


def window(p, c, s):
    near = p.atol + p.rtol * (abs(c) - s)
    far = p.atol + p.rtol * (abs(c) + s)
    lo = directed(c + s - near, True)
    hi = directed(c - s + near, False)
    if not (LOW < lo <= HIGH and LOW <= hi < HIGH):
        raise Unresolved("a cut requires a nonfinite neighbour")
    if not (value(lo - 1) < c - s - far and c + s + far < value(hi + 1)):
        raise Unresolved("boundary undecided, try higher --order or --bits")
    return lo, hi


@dataclass
class Proposal:
    windows: list
    rows: list

    def pack(self):
        return b"".join(struct.pack("<QQ", *w) for w in self.windows)


def propose(p, order, bits, encode=window):
    if order < 2 or bits < 1:
        raise ValueError("use order >= 2 and a positive precision")
    x, s = p.initial, Q(0)
    rows = []
    windows = []
    for j in range(p.steps + 1):
        try:
            if j:
                x, s, rest = advance(p, x, s, order, 2**bits)
                rows.append((x, s, rest))
            for i in p.observe:
                try:
                    windows.append(encode(p, x[i], s))
                except Unresolved as e:
                    raise Unresolved(f"{p.variables[i]}: {e}") from e
        except Unresolved as e:
            raise Unresolved(f"step {j}: {e}") from e
    return Proposal(windows, rows)
