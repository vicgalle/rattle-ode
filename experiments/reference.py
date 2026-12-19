"""High precision numerical references, outside the trusted proof.

The recurrence here uses physical time. It is intentionally independent
of both the generic polynomial evaluator and the RK4 stage calculations.
"""

from decimal import Decimal as D, localcontext


def product(a, b, j):
    return sum(a[i] * b[j - i] for i in range(j + 1))


def coefficients(name, state, order):
    series = [[a] for a in state]
    squares = []
    for j in range(order):
        if name == "top":
            x, y, z = series
            rhs = (-product(y, z, j), product(z, x, j), -product(x, y, j))
        elif name == "lorenz":
            x, y, z = series
            rhs = (
                10 * (y[j] - x[j]),
                28 * x[j] - y[j] - product(x, z, j),
                product(x, y, j) - 8 * z[j] / 3,
            )
        elif name == "duffing":
            x, v, c, s = series
            squares.append(product(x, x, j))
            rhs = (
                v[j],
                x[j] - product(squares, x, j) - v[j] / 5 + 3 * c[j] / 10,
                -6 * s[j] / 5,
                6 * c[j] / 5,
            )
        else:
            raise ValueError(name)
        for coeff, f in zip(series, rhs, strict=True):
            coeff.append(f / (j + 1))
    return series


def horner(coeff, t):
    x = D(0)
    for c in reversed(coeff):
        x = c + t * x
    return x


def reference(p, power, digits, order):
    with localcontext() as ctx:
        ctx.prec = digits
        h = D(1) / 2**power
        values = [tuple(D(a.numerator) / a.denominator for a in p.initial)]
        events = []
        for j in range(int(p.end * 2**power)):
            coeff = coefficients(p.name, values[-1], order)
            nxt = tuple(horner(c, h) for c in coeff)
            if values[-1][p.observable] < p.threshold <= nxt[p.observable]:
                lo, hi = D(0), h
                for _ in range(4 * digits):
                    mid = (lo + hi) / 2
                    if mid == lo or mid == hi:
                        break
                    if horner(coeff[p.observable], mid) < p.threshold:
                        lo = mid
                    else:
                        hi = mid
                events.append(j * h + (lo + hi) / 2)
            values.append(nxt)
        if len(events) != 1:
            raise ValueError(
                f"{p.name}: expected a single crossing, found {len(events)}"
            )
        return values, events[0]


def checked_reference(p):
    """Repeat with a finer step, higher order and higher precision."""
    k = p.power + 2
    low, t0 = reference(p, k, 60, 30)
    high, t = reference(p, k + 1, 85, 42)
    values = high[::2]
    with localcontext() as ctx:
        ctx.prec = 85
        diffs = [
            abs(a - b)
            for left, right in zip(low, values, strict=True)
            for a, b in zip(left, right, strict=True)
        ]
        discrepancy = max(abs(t0 - t), *diffs)
        if discrepancy >= D("1e-50"):
            raise ValueError(f"unresolved reference for {p.name}: {discrepancy}")
        if p.name == "top":
            # Use the known solution only after both numerical runs.
            shift = D(3).ln()
            errors = [abs(t - shift)]
            for j, (x, y, z) in enumerate(values):
                a = (D(j) / 2**k - shift).exp()
                sech = 2 * a / (a * a + 1)
                tanh = (a * a - 1) / (a * a + 1)
                errors.extend((abs(x - sech), abs(y - tanh), abs(z - sech)))
            if max(errors) >= D("1e-65"):
                raise ValueError(
                    f"Euler top reference disagrees with closed form: {max(errors)}"
                )
        return values, t, discrepancy
