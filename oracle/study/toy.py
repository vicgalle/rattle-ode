"""Independently enumerate every answer vector in a small binary format.

The significand includes the implicit bit. Subnormal spacing is one.
Queries use the exact target's spacing, including at a power of two.
"""


def require(predicate, message):
    if not predicate:
        raise ValueError(message)


def counts(precision, exponent_bits, p):
    digit = 1 << (precision - 1)
    last = ((1 << exponent_bits) - 1) * digit - 1
    denominator = 1 << p
    scale = 4 * denominator

    def lattice(i):
        e, fraction = divmod(i, digit)
        unit = 1 << max(0, e - 1)
        return (digit + fraction if e else fraction) * unit, unit

    magnitudes = [lattice(i) for i in range(last + 1)]
    candidates = [s * x * scale for x, _ in magnitudes for s in (-1, 1) if s == 1 or x]
    n = len(candidates)
    changes = sum(a[1] != b[1] for a, b in zip(magnitudes, magnitudes[1:]))
    upper = digit * denominator // 2 - 1
    caps = (denominator, upper) if p else range(1, upper + 1)
    seen = {k: set() for k in caps}
    one = set()
    for x, unit in magnitudes:
        # Include the last, open-ended gap up to the overflow boundary.
        # All candidate cuts are at integer or half spacing, or on the
        # requested dyadic grid. Quarter steps sample both sides and ties.
        for j in range(scale):
            y = x * scale + j * unit
            for sign in (-1, 1):
                scores = [1 + (abs(z - sign * y) - 1) // (4 * unit) for z in candidates]
                for k, vectors in seen.items():
                    vectors.add(tuple(min(a, k + 1) for a in scores))
                if not p:
                    one.add(tuple(a <= 1 for a in scores))
    if not p:
        require(len(one) == 2 * n + 1 + 2 * changes - 2, "one-ULP count")
    for k, vectors in seen.items():
        expected = 2 * denominator * n + 1 if p else 2 * n + 1 + 2 * changes * k
        require(len(vectors) == expected, f"p={p}, k={k}: {len(vectors)} vs {expected}")
    return n, len(one), {k: len(v) for k, v in seen.items()}


if __name__ == "__main__":
    for p in range(4):
        n, one, result = counts(precision=4, exponent_bits=3, p=p)
        if one:
            print(f"{n} finite values, one ULP alone gives {one} classes")
        print(f"p={p}, classes by maximum budget in units of 2^-{p} ULP", result)
