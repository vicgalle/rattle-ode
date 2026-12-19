"""A fixed one-ULP test. See OneUlp, OneBytes and OneCheck for the proofs."""

import argparse
from pathlib import Path
import struct

from compact import BLOCK, SIDE, compact_entry
from model import SIGN

TOP = 2047 * (1 << 52) - 1
END = 16384 * TOP
WORD = struct.Struct("<Q")


def rank(z):
    """Choose a magnitude interval from a certified half-tick coordinate."""
    if z >= END:
        return 2 * TOP - (z == END)
    m, d = divmod(z, 16384)
    band = max(0, z // BLOCK - 1)
    if band and m == ((band + 1) << 52):
        if not d:
            return 2 * TOP + band
        return 2 * m + (d > 8192)
    return 2 * m + (d > 0)


def size(n):
    return 8 * n + (n + 7) // 8


def pack(targets):
    """Specialize a local-spacing meter without reintegrating the IVP."""
    if not targets or len(targets) % 16:
        raise ValueError("expected a nonempty array of local-spacing entries")
    n = len(targets) // 16
    data = bytearray(size(n))
    for i in range(n):
        cell = int.from_bytes(targets[16 * i : 16 * (i + 1)], "little")
        side, z = divmod(compact_entry(cell, "ulp"), SIDE)
        WORD.pack_into(data, i * 8, rank(z))
        data[n * 8 + i // 8] |= side << (i % 8)
    return bytes(data)


def tag(side, r, b):
    negative, m = divmod(b, SIGN)
    if m > TOP:
        return 2
    if r and m and negative != side:
        return 1
    if r < 2 * TOP:
        return int(abs(2 * m - r) > 2)
    if r == 2 * TOP:
        return int(m != TOP)
    center = (r - 2 * TOP + 1) << 52
    return int(r > 2 * TOP + 2045 or not center - 2 <= m <= center + 1)


def portable(blob, trace):
    """Unverified Python port of the Rattle oneulp scan."""
    n, rem = divmod(len(trace), 8)
    if not n or rem or size(n) != len(blob):
        return 3, 0
    for i, (b,) in enumerate(WORD.iter_unpack(trace)):
        side = (blob[8 * n + i // 8] >> (i % 8)) & 1
        status = tag(side, WORD.unpack_from(blob, i * 8)[0], b)
        if status:
            return status, i
    return 0, n


def extra(side, r, b):
    """Encode the rank relative to a supplied nearest binary64 word."""
    m = b % SIGN
    if not m:
        return 1 + side if r else 0
    return {0: 0, 1: 1, -1: 2}.get(r - 2 * m, 3)


def recover(b, c):
    """The fourth symbol covers a spacing change and the tie above it."""
    sign, m = divmod(b, SIGN)
    if m > TOP:
        raise ValueError("nonfinite reference")
    if not m:
        return (c - 1, 1) if c else (0, 0)
    exponent, fraction = divmod(m, 1 << 52)
    if c == 3 and (exponent < 2 or fraction > 1):
        raise ValueError("the fourth symbol requires a spacing change")
    if c == 1 and exponent >= 2 and not fraction:
        raise ValueError("a nearest power of two cannot select this gap")
    other = 2 * TOP + exponent - 1 if not fraction else 2 * m - 2
    return sign, (2 * m, 2 * m + 1, 2 * m - 1, other)[c]


def restore(reference, bits):
    n, rem = divmod(len(reference), 8)
    if (
        not n
        or rem
        or len(bits) != (n + 3) // 4
        or (n % 4 and bits[-1] >> (2 * (n % 4)))
    ):
        raise ValueError("invalid supplement length or padding")
    data = bytearray(size(n))
    for i, (b,) in enumerate(WORD.iter_unpack(reference)):
        c = (bits[i // 4] >> (2 * (i % 4))) & 3
        s, r = recover(b, c)
        if s > 1 or not s <= r <= 2 * TOP + 2045 or extra(s, r, b) != c or tag(s, r, b):
            raise ValueError(f"invalid supplement at scalar {i}")
        WORD.pack_into(data, i * 8, r)
        data[8 * n + i // 8] |= s << (i % 8)
    return bytes(data)


def supplement(reference, packed):
    n, rem = divmod(len(reference), 8)
    if not n or rem or len(packed) != size(n):
        raise ValueError("expected one rank and sign per reference word")
    bits = bytearray((n + 3) // 4)
    for i, (b,) in enumerate(WORD.iter_unpack(reference)):
        s = (packed[8 * n + i // 8] >> (i % 8)) & 1
        r = WORD.unpack_from(packed, 8 * i)[0]
        bits[i // 4] |= extra(s, r, b) << (2 * (i % 4))
    result = bytes(bits)
    if restore(reference, result) != packed:
        raise ValueError("the reference and table do not match")
    return result


def with_table(source, data, steps):
    """Bind the literal bytes to the universal first-failure theorem."""
    names = []
    tail = "[]"
    for j in reversed(range(0, len(data), 64)):
        name = f"chunk{j}"
        entries = [str(x) for x in data[j : j + 64]]
        names.append(f"abbrev {name} : Bytes\n{name} = " + " ∷ ".join(entries + [tail]))
        tail = name
    body = "\n\n".join(names)
    return f"""from Prim.Native.Nat use ℕ
use conformance.OneBytes as Packed
use conformance.OneCheck as First
from conformance.Encoding use BytesOnly
from conformance.Segment use Solution
from conformance.Compile use target
from oneulp use Report
from std.Path use refl, ◌≡◌
{source}
{body}

abbrev pub packed : Bytes
packed = {tail}

pub exact_bytes : Packed.pack table ≡ packed
exact_bytes = refl

pub one_ulp : (sol : Solution problem.model {steps})
    → (x : Bytes) → BytesOnly x → (out : ℕ × ℕ)
    → Report packed x out → First.Verdict table (target problem table sol) x out
one_ulp sol x b out report = First.specialize problem table {steps} certified spacing sol x b out
    (rw exact_bytes report)
"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Keep an existing nearest reference and two more bits per scalar."
    )
    parser.add_argument("action", choices=("supplement", "restore"))
    parser.add_argument(
        "reference", type=Path, help="verified nearest words, e.g. best.f64"
    )
    parser.add_argument(
        "source", type=Path, help="one-ulp.bin or the supplement to restore from"
    )
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    try:
        convert = supplement if args.action == "supplement" else restore
        result = convert(args.reference.read_bytes(), args.source.read_bytes())
        with args.destination.open("xb") as target:
            target.write(result)
        print(
            f"Wrote {len(result)} bytes. Check the restored table against its certified digest before use."
        )
    except (OSError, ValueError) as error:
        parser.error(str(error))
