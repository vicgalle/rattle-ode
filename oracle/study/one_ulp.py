"""Validate the packed one-ULP scanner and compare ways to answer the same question."""

import argparse
import csv
from fractions import Fraction
import gzip
import json
import os
from pathlib import Path
import platform
from statistics import median
import struct
import tempfile

from cases import HERE, OUT, floats
from certificate import digest
import fixed_ulp
from model import directed, HIGH, LOW, value, SIGN, LAST
from ode_oracle import catalog, portable, scan, measure
from reference import parse_mp, nearest
from run import timings
from ticks import ULP_TICKS, portable_score
from validate import archives
from verify import require, save, csv_rows, validate_table


def cuts(intervals, units, compact):
    """Use exact CAPD-MP endpoints to derive two inclusive word cutoffs."""
    output = bytearray()
    for i, ((a, b), step) in enumerate(zip(intervals, units, strict=True)):
        tol = step * ULP_TICKS
        lo, hi = directed(b - tol, True), directed(a + tol, False)
        require(
            LOW < lo <= hi < HIGH
            and Fraction(value(lo - 1)) < a - tol
            and b + tol < Fraction(value(hi + 1)),
            f"ambiguous MP one-ULP interval at {i}",
        )
        output.extend(struct.pack("<QQ", lo, hi))
        r = struct.unpack_from("<Q", compact, 8 * i)[0]
        side = (compact[8 * len(intervals) + i // 8] >> (i % 8)) & 1
        for key in range(lo - 1, hi + 2):
            x = key - SIGN if key >= SIGN else LAST - key
            require(
                fixed_ulp.tag(side, r, x) == int(not lo <= key <= hi),
                f"word cutoff mismatch at {i}",
            )
    return bytes(output)


def tables(name, meta, raw, out):
    info = meta["tables"]["ulp"]
    start = info["offset"]
    meter = raw[start : start + info["table_bytes"]]
    require(digest(meter) == info["table"], "unstable meter")
    intervals, _ = parse_mp(out / "extended-mp" / (name + ".gz"))
    units = validate_table(intervals, meter, True)
    compact = fixed_ulp.pack(meter)
    wide = cuts(intervals, units, compact)
    rounded = nearest(intervals)
    for (lo, hi), r, step in zip(intervals, rounded, units, strict=True):
        require(
            max(abs(lo - r), abs(hi - r)) < 4096 * step,
            "half-ULP condition not confirmed",
        )
    best = b"".join(struct.pack("<d", float(y)) for y in rounded)
    require(digest(best) == info["example"], "different nearest file")
    return {"one": compact, "cuts": wide, "meter": meter}, best, rounded, units


def first_against(values, rounded, units):
    for i, (v, r, h) in enumerate(zip(values, rounded, units, strict=True)):
        if abs(Fraction(v) - r) > ULP_TICKS * h:
            return i
    return len(rounded)


def check_timings(record, name, blobs, best, n):
    """Reconstruct every benchmark input. Wall-clock times are observations."""
    data = record["tables"][name]
    require(data["reference"] == digest(best) and data["cells"] == n, name + " trace")
    for label, blob in blobs.items():
        series = data[label]
        require(series["table"] == digest(blob), name + " " + label + " benchmark")
        require(
            series["runs"] == 1_000_000 // n + 1
            and len(series["ns"]) == 9
            and all(type(t) is int and t > 0 for t in series["ns"]),
            name + " " + label + " batches",
        )


def check(out, binary):
    timing_path = out / "one_ulp_timings.json"
    recorded = None
    if timing_path.exists():
        recorded = json.loads(timing_path.read_text())
        require(recorded["tables"].keys() == catalog().keys(), "timing grid list")
        for key in ("one_sha256", "baseline_sha256"):
            require(len(bytes.fromhex(recorded[key])) == 32, key)
        if (out / "timings.json").exists():
            earlier = json.loads((out / "timings.json").read_text())
            require(
                earlier["native_sha256"] == recorded["baseline_sha256"],
                "baseline executable changed",
            )
    group = archives(out)
    with (out / "extended_runs.csv").open() as f:
        scores = {
            (r["problem"], r["solver"]): int(r["result"])
            for r in csv.DictReader(f)
            if r["mode"] == "ulp"
        }
    raw = gzip.decompress((HERE / "data/tables.bin.gz").read_bytes())
    summary = []
    runs = []
    for name, meta in catalog().items():
        blobs, best, rounded, units = tables(name, meta, raw, out)
        n = len(rounded)
        packed = blobs["one"]
        if recorded:
            check_timings(recorded, name, blobs, best, n)
        extra = fixed_ulp.supplement(best, packed)
        require(fixed_ulp.restore(best, extra) == packed, "two-bit round trip")
        require(
            fixed_ulp.portable(packed, best) == (0, n), name + " nearest file failed"
        )
        with tempfile.TemporaryDirectory() as work:
            table = Path(work) / "one.bin"
            file = Path(work) / "candidate.f64"
            table.write_bytes(packed)
            firsts = {}
            for solver, data in group[name].items():
                status, k = fixed_ulp.portable(packed, data)
                require(
                    (status, k) == portable(blobs["cuts"], data), name + " MP disagrees"
                )
                require(
                    (status == 0) == (scores[name, solver] <= ULP_TICKS),
                    name + " meter disagrees",
                )
                if binary:
                    file.write_bytes(data)
                    require(
                        scan(binary, table, file) == (status, k),
                        name + " Rattle disagrees",
                    )
                proxy = first_against(floats(data), rounded, units)
                require(
                    k <= proxy,
                    name + " rounded failure precedes the true first failure",
                )
                firsts[digest(data)] = (k, proxy)
                runs.append(
                    dict(
                        problem=name,
                        solver=solver,
                        status=status,
                        index=k,
                        proxy_index=proxy,
                    )
                )
        record = dict(
            problem=name,
            entries=n,
            bytes=len(packed),
            extra_bytes=len(extra),
            sha256=digest(packed),
            extra_sha256=digest(extra),
            runs=len(group[name]),
            distinct=len(firsts),
            passed=sum(k == n for k, _ in firsts.values()),
            false_pass=sum(k < n and r == n for k, r in firsts.values()),
            false_fail=sum(r < n and k == n for k, r in firsts.values()),
            different_first=sum(k != r and max(k, r) < n for k, r in firsts.values()),
        )
        summary.append(record)
        print(name, n, "entries,", len(group[name]), "files", flush=True)
    savefiles = {"one_ulp.csv": csv_rows(summary), "one_ulp_runs.csv": csv_rows(runs)}
    totals = {
        key: sum(row[key] for row in summary)
        for key in record
        if key not in {"problem", "sha256", "extra_sha256"}
    }
    print(totals)
    return savefiles


def bench(out, binary, baseline):
    """Time full traversals on identical data. Keep CPU affinity and all batches."""
    raw = gzip.decompress((HERE / "data/tables.bin.gz").read_bytes())
    timings_by_grid = {}
    result = dict(
        one_sha256=digest(binary.read_bytes()),
        baseline_sha256=digest(baseline.read_bytes()),
        cpus=sorted(os.sched_getaffinity(0)),
        kernel=platform.release(),
        machine=platform.machine(),
        tables=timings_by_grid,
    )
    for name, meta in catalog().items():
        blobs, best, rounded, _ = tables(name, meta, raw, out)
        n = len(rounded)
        stats = {"reference": digest(best), "cells": n}
        timings_by_grid[name] = stats
        with tempfile.TemporaryDirectory() as work:
            table = Path(work) / "table"
            trace = Path(work) / "best.f64"
            trace.write_bytes(best)
            for label, data in blobs.items():
                table.write_bytes(data)
                exe = binary if label == "one" else baseline
                if label == "meter":
                    expected = portable_score(data, best)
                    require(
                        measure(exe, table, trace) == expected,
                        "meter benchmark mismatch",
                    )
                    require(expected[0] <= ULP_TICKS, "reference did not pass")
                else:
                    expected = (0, n)
                    require(
                        scan(exe, table, trace) == expected,
                        "scanner benchmark mismatch",
                    )
                series = timings(
                    exe, table, trace, expected, 1_000_000 // n + 1, label == "meter"
                )
                stats[label] = {"table": digest(data), **series}
        print(
            name,
            {k: round(median(stats[k]["ns"]) / stats[k]["runs"] / n, 3) for k in blobs},
            "ns/scalar",
            flush=True,
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--binary", type=Path, help="path to the oneulp executable")
    parser.add_argument(
        "--baseline", type=Path, help="path to the general oracle for timing"
    )
    parser.add_argument(
        "--timings", type=Path, help="record comparison timings in a new file"
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.timings:
        if not (args.binary and args.baseline) or args.write:
            parser.error("timing needs --binary and --baseline, without --write")
        report = bench(args.out, args.binary, args.baseline)
        with args.timings.open("x") as f:
            json.dump(report, f, indent=2)
            f.write("\n")
    else:
        if args.baseline:
            parser.error("--baseline needs --timings")
        save(args.out, check(args.out, args.binary), args.write)
