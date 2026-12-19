"""Untrusted proposals and exact-arithmetic reference reader for both meters."""

from fractions import Fraction as Q
import math
import struct

from model import LAST, MAX_FINITE, Unresolved, directed

SCALE = 1 << 80
# A tick represents 2^(shift-1087). In the ULP mode the denominator
# includes 13 fractional bits beyond the local binary64 spacing.
DENOM = 1 << 1087
ABSOLUTE = 1007
ULP_TICKS = 8192
BIAS = 1 << 115
LIMIT = 4 * BIAS
OVERFLOW = LAST + 1
NONFINITE = LAST + 2
MALFORMED = LAST + 3


def binade(q):
    """floor(log2(abs(q))) + 1022, with subnormals and zeros in bin zero."""
    if not q:
        return 0
    q = abs(q)
    k = q.numerator.bit_length() - q.denominator.bit_length()
    if q < Q(2) ** k:
        k -= 1
    return max(0, k + 1022)


def target(c, s, ulp):
    shift = binade(c) if ulp else ABSOLUTE
    if shift > 2045:
        raise Unresolved("coordinate outside binary64 binades")
    step = Q(1 << shift, DENOM)
    low = BIAS + (c - s) / step
    high = BIAS + (c + s) / step
    a = math.floor(low)
    b = math.ceil(high)
    if not BIAS // 2 <= a <= b <= 3 * BIAS // 2:
        raise Unresolved("coordinate outside the supported range")
    if high >= a + 1 or low <= b - 1:
        raise Unresolved("unresolved tick boundary, try higher --order or --bits")
    far = a >= BIAS + 2**65 or b <= BIAS - 2**65
    if ulp:
        if (shift and not far) or not (BIAS - 2**66 < b and a < BIAS + 2**66):
            raise Unresolved("uncertain binade, try higher --order or --bits")
    elif a != b and not far:
        raise Unresolved(
            "nonintegral tick too near zero, use a fixed threshold or --ulp"
        )
    total = shift * LIMIT + a + b
    return total & LAST, total >> 64


def encode(p, c, s):
    return target(c, s, False)


def ulps(p, c, s):
    return target(c, s, True)


def split(lo, hi):
    shift, total = divmod((hi << 64) + lo, LIMIT)
    return total, Q(1 << shift, DENOM)


def portable_score(blob, trace):
    if not blob or len(blob) % 16 or len(blob) != 2 * len(trace):
        return MALFORMED, 0
    best = 0
    index = 0
    for i, ((lo, hi), (x,)) in enumerate(
        zip(
            struct.iter_unpack("<QQ", blob),
            struct.iter_unpack("<d", trace),
            strict=True,
        )
    ):
        if not math.isfinite(x):
            return NONFINITE, i
        total, step = split(lo, hi)
        center = BIAS + Q(x) / step
        cost = min(
            OVERFLOW,
            max(math.ceil(center) - total // 2, (total + 1) // 2 - math.floor(center)),
        )
        if cost > best:
            best = cost
            index = i
    return best, index


def optimum(blob):
    """Propose an optimal binary64 file and a gap where tighter budgets fail.

    The midpoint between the bracketing ticks is only a way to guess good
    words. AnTT checks both the witness and the impossibility statement.
    """
    centers = []
    for lo, hi in struct.iter_unpack("<QQ", blob):
        total, step = split(lo, hi)
        centers.append((total - 2 * BIAS) * step / 2)
    # Minimize over finite words. A target just beyond the last word
    # can still be in the top binade even if float(c) would overflow.
    example = b"".join(
        struct.pack("<d", float(max(-MAX_FINITE, min(c, MAX_FINITE)))) for c in centers
    )
    best, i = portable_score(blob, example)
    cut = directed(centers[i], False)
    return example, best, i, cut
