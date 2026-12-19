"""Store certified meter entries at 78 or 116 bits per scalar.

This is an unverified transport utility. The reference encodings and their
meaning are proved in LocalStorage.antt and Storage.antt. The reader always
receives the original 16-byte entries after expansion.
"""

import argparse
from pathlib import Path

from ticks import ABSOLUTE, BIAS, LIMIT

WIDTH = {"ulp": 78, "absolute": 116}
BLOCK = 1 << 66
SIDE = 1 << 77
START = BIAS - BLOCK


def compact_entry(cell, mode):
    """Preserve the half-tick coordinate even beyond the last finite word."""
    p, c = divmod(cell, LIMIT)
    distance = abs(c - 2 * BIAS)
    if mode == "ulp":
        if p > 2045 or distance >= 2 * BLOCK or (p and distance < BLOCK):
            raise ValueError("outside the local-spacing domain")
        return p * BLOCK + distance + (SIDE if c < 2 * BIAS else 0)

    if p != ABSOLUTE or distance > BIAS or (distance < BLOCK and c % 2):
        raise ValueError("outside the absolute domain")
    x = c - BIAS
    holes = max(0, x - START) // 2 if x <= BIAS + BLOCK else BLOCK
    return x - holes


def expand_entry(code, mode):
    if mode == "ulp":
        negative, z = divmod(code, SIDE)
        p = max(0, z // BLOCK - 1)
        distance = z - p * BLOCK
        if p > 2045 or (negative and not distance):
            raise ValueError("unused local-spacing code")
        return p * LIMIT + 2 * BIAS + (-distance if negative else distance)

    if code > 2 * BIAS - BLOCK:
        raise ValueError("unused absolute code")
    holes = max(0, code - START) if code <= BIAS else BLOCK
    return ABSOLUTE * LIMIT + BIAS + code + holes


def pack(data, mode):
    return pack_entries(data, WIDTH[mode], lambda cell: compact_entry(cell, mode))


def pack_entries(data, width, encode):
    """Concatenate fixed-width codes low bit first. Only the last byte is padded."""
    if not data or len(data) % 16:
        raise ValueError("expected a nonempty array of 16-byte entries")
    output = bytearray()
    pending = bits = 0
    for pos in range(0, len(data), 16):
        cell = int.from_bytes(data[pos : pos + 16], "little")
        code = encode(cell)
        if not 0 <= code < 1 << width:
            raise ValueError("entry outside code range")
        pending |= code << bits
        whole, bits = divmod(bits + width, 8)
        output.extend((pending % (1 << (8 * whole))).to_bytes(whole, "little"))
        pending >>= 8 * whole
    if bits:
        output.append(pending)
    return bytes(output)


def unpack(data, mode):
    """Recover the exact little-endian table, checking unused codes and padding."""
    return expand_entries(data, WIDTH[mode], lambda code: expand_entry(code, mode))


def expand_entries(data, width, expand):
    """Build 16-byte entries from a stream of fixed-width codes."""
    count, unused = divmod(8 * len(data), width)
    if not count or unused >= 8 or data[-1] >> (8 - unused):
        raise ValueError("invalid length or padding")
    output = bytearray()
    for pos in range(0, count * width, width):
        word = int.from_bytes(data[pos // 8 : (pos + width + 7) // 8], "little")
        code = (word >> (pos % 8)) % (1 << width)
        output.extend(expand(code).to_bytes(16, "little"))
    return bytes(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["pack", "unpack"])
    parser.add_argument("mode", choices=WIDTH)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    try:
        data = args.source.read_bytes()
        if args.action == "pack":
            result = pack(data, args.mode)
            if unpack(result, args.mode) != data:
                raise ValueError("failed to reproduce the input table")
        else:
            result = unpack(data, args.mode)
        with args.destination.open("xb") as out:
            out.write(result)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"{len(data)} bytes in, {len(result)} bytes out")


if __name__ == "__main__":
    main()
