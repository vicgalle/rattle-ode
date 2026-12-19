"""Exploratory benchmark for a nearest double with a stored ULP correction.

Inspired by libc-test's math tests. Only the residual is rounded. Reconstruct
and evaluate the reference using rationals, giving this baseline every bit
it stores. No result from this script is a premise of the proofs.
"""

import argparse
import csv
from fractions import Fraction as Q
import gzip
import math
from pathlib import Path
import struct

from cases import HERE, OUT, floats
from certificate import digest
from ode_oracle import catalog
from reference import parse_mp, nearest
from ticks import OVERFLOW
from validate import archives
from verify import csv_rows, require, save, spacing, validate_table


def rn(x, bits):
    """Round a residual of magnitude at most one to nearest, ties to even."""
    require(abs(x) <= 1, "residual out of range")
    precision, tiny, fmt = {
        16: (11, -24, "<e"),
        32: (24, -149, "<f"),
        64: (53, -1074, "<d"),
    }[bits]
    if not x:
        return Q(0)
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2) ** e:
        e -= 1
    step = Q(2) ** max(tiny, e - precision + 1)
    result = step * round(x / step)
    require(
        Q(struct.unpack(fmt, struct.pack(fmt, float(result)))[0]) == result,
        "correction not representable",
    )
    return result


def correct(mp, rounded, bits):
    """Both interval endpoints must give exactly the same stored residual."""
    points = []
    for (lo, hi), r in zip(mp, rounded, strict=True):
        scale = spacing(r)
        a = rn((r - lo) / scale, bits)
        b = rn((r - hi) / scale, bits)
        require(a == b, "CAPD-MP cannot settle the stored correction")
        points.append(r - a * scale)
    return points


def bracket(x, unit):
    z = x / unit
    return math.floor(z), math.ceil(z)


def changed_sample(name, i, r, interval, y, unit):
    """Find a concrete word/budget query distinguishing the two local tests."""
    a, b = interval
    x = float(r)
    for probe in (x, math.nextafter(x, -math.inf), math.nextafter(x, math.inf)):
        lo = math.ceil(max(Q(0), Q(probe) - b, a - Q(probe)) / unit)
        hi = math.ceil(max(Q(probe) - a, b - Q(probe)) / unit)
        require(lo == hi, "unresolved score")
        proxy = math.ceil(abs(Q(probe) - y) / unit)
        if proxy != lo:
            require(min(lo, proxy) <= 8192, "expected disagreement within one ULP")
            return dict(
                problem=name,
                index=i,
                candidate=probe.hex(),
                reference=x.hex(),
                correction=float((r - y) / spacing(r)).hex(),
                exact=lo,
                corrected=proxy,
                budget=min(lo, proxy),
            )
    raise ValueError(f"No distinguishing query at {name} sample {i}")


def evaluate(out):
    data = archives(out)
    with (out / "ranges.csv").open() as source:
        scores = {
            (r["problem"], r["mode"], r["sha256"]): int(r["exact"])
            for r in csv.DictReader(source)
        }
    blob = gzip.decompress((HERE / "data/tables.bin.gz").read_bytes())
    summary = []
    examples = []
    for name, spec in catalog().items():
        mp, _ = parse_mp(out / "extended-mp" / (name + ".gz"))
        rounded = nearest(mp)
        refs = {p: correct(mp, rounded, p) for p in (16, 32, 64)}
        files = {digest(f): list(map(Q, floats(f))) for f in data[name].values()}
        for mode, meta in spec["tables"].items():
            if mode == "fixed":
                continue
            j = meta["offset"]
            table = blob[j : j + meta["table_bytes"]]
            require(digest(table) == meta["table"], "table digest")
            packed = b"".join(struct.pack("<d", float(r)) for r in rounded)
            require(digest(packed) == meta["example"], "reference digest")
            units = validate_table(mp, table, mode == "ulp")
            for bits, points in refs.items():
                changed = 0
                for i, (bounds, y, unit) in enumerate(
                    zip(mp, points, units, strict=True)
                ):
                    if mode == "ulp":
                        require(spacing(y) == 8192 * unit, "corrected spacing differs")
                    if bracket(y, unit) != bracket(bounds[0], unit):
                        changed += 1
                        if mode == "ulp" and (bits >= 32 or changed == 1):
                            # Keep only the first binary16 example on each grid.
                            examples.append(
                                {
                                    "bits": bits,
                                    **changed_sample(
                                        name, i, rounded[i], bounds, y, unit
                                    ),
                                }
                            )
                fp = ff = at_one = largest = 0
                for sha, xs in files.items():
                    exact = scores[name, mode, sha]
                    proxy = min(
                        OVERFLOW,
                        max(
                            math.ceil(abs(x - y) / unit)
                            for x, y, unit in zip(xs, points, units, strict=True)
                        ),
                    )
                    fp += proxy < exact
                    ff += proxy > exact
                    at_one += mode == "ulp" and (proxy <= 8192) != (exact <= 8192)
                    largest = max(largest, abs(proxy - exact))
                summary.append(
                    dict(
                        problem=name,
                        mode=mode,
                        residual_bits=bits,
                        cells=len(mp),
                        changed_cells=changed,
                        files=len(files),
                        false_pass=fp,
                        false_fail=ff,
                        changed_1ulp=at_one if mode == "ulp" else None,
                        max_ticks=largest,
                    )
                )
    for mode in ("ulp", "absolute"):
        for bits in (16, 32, 64):
            rows = [
                r for r in summary if r["mode"] == mode and r["residual_bits"] == bits
            ]
            print(
                mode,
                bits,
                {
                    k: sum(r[k] or 0 for r in rows)
                    for k in (
                        "cells",
                        "changed_cells",
                        "files",
                        "false_pass",
                        "false_fail",
                        "changed_1ulp",
                    )
                },
                "largest",
                max(r["max_ticks"] for r in rows),
            )
    return {
        "residuals.csv": csv_rows(summary),
        "residual_queries.csv": csv_rows(examples),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    save(args.out, evaluate(args.out), args.write)
