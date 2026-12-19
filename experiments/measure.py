"""Collect native grid samples, CAPD enclosures, reference errors and raw times."""

import argparse
from decimal import Decimal as D, localcontext
import gzip
import hashlib
import json
from pathlib import Path
import struct
import subprocess

from proofs import EVENT_SCALE, inputs, machine
from reference import checked_reference
from witnesses import PROBLEMS, SCALE, bracket, trace


def bits(x):
    return struct.unpack(">Q", struct.pack(">d", x))[0]


def from_bits(x):
    return struct.unpack(">d", struct.pack(">Q", x))[0]


def interval(hex_pair):
    lo, hi = (D.from_float(float.fromhex(x)) for x in hex_pair)
    if not (lo.is_finite() and hi.is_finite() and lo <= hi):
        raise ValueError(f"invalid interval {hex_pair}")
    return lo, hi


def lines(*args):
    out = subprocess.check_output(list(map(str, args)), text=True, timeout=90)
    return [line.split() for line in out.splitlines()]


def capture(binary, capd, p, k, n):
    runs = max(1, 1_000_000 // n)
    native = lines(binary, p.name, k, n, runs)
    other = lines(capd, p.name, k, n)
    if len(native) != n + 10 or len(other) != n + 11:
        raise ValueError("unexpected number of driver output records")
    states = []
    for j in range(n + 1):
        a, b = native[j], other[j]
        if a[:2] != ["state", str(j)] or b[:2] != a[:2]:
            raise ValueError("misaligned grid data")
        dims = len(p.initial)
        if len(a) != 6 or len(b) != 2 + 2 * dims:
            raise ValueError("wrong number of coordinates")
        states.append([list(map(int, a[2 : 2 + dims])), b[2:]])
    event = other[n + 1]
    if event[0] != "event" or len(event) != 3:
        raise ValueError("missing CAPD section crossing")
    if any(row[0] != "ns" for row in native[-9:] + other[-9:]):
        raise ValueError("missing timing measurements")
    timings = {
        "batch_runs": runs,
        "batch_ns": [int(row[1]) for row in native[-9:]],
        "capd_flow_ns": [int(row[1]) for row in other[-9:]],
        "capd_grid_ns": [int(row[2]) for row in other[-9:]],
        "capd_event_ns": [int(row[3]) for row in other[-9:]],
    }
    return {"states": states, "capd_event": event[1:]}, timings


def analyze(p, k, n, raw, reference):
    """Independently bound the *same* binary64 samples using CAPD endpoints."""
    values, when, _ = reference
    aligned = values[:: 2 ** (p.power + 2 - k)]
    candidates = trace(p, k, n)
    maxima = {
        "sample_error": D(0),
        "capd_error_lower": D(0),
        "capd_error_upper": D(0),
        "capd_grid_width": D(0),
        "endpoint_error": D(0),
        "capd_endpoint_width": D(0),
    }
    with localcontext() as ctx:
        ctx.prec = 100
        for j, (record, real, proposed, radius) in enumerate(
            zip(
                raw["states"], aligned, candidates.states, candidates.radii, strict=True
            )
        ):
            actual, enclosure = record
            if actual != [bits(x) for x in proposed]:
                raise ValueError(
                    f"native/model disagreement for {p.name} k={k} step={j}"
                )
            for i, (word, ref) in enumerate(zip(actual, real, strict=True)):
                val = D.from_float(from_bits(word))
                left, right = interval(enclosure[2 * i : 2 * i + 2])
                if not left <= ref <= right:
                    raise ValueError(
                        f"CAPD/reference disagreement {p.name} k={k} j={j} i={i}"
                    )
                err = abs(val - ref)
                if err > D(radius.numerator) / radius.denominator:
                    raise ValueError(
                        "numerical error exceeds the proposed local radius"
                    )
                maxima["sample_error"] = max(maxima["sample_error"], err)
                maxima["capd_error_lower"] = max(
                    maxima["capd_error_lower"], left - val, val - right
                )
                maxima["capd_error_upper"] = max(
                    maxima["capd_error_upper"], val - left, right - val
                )
                maxima["capd_grid_width"] = max(maxima["capd_grid_width"], right - left)
                if j == n:
                    maxima["endpoint_error"] = max(maxima["endpoint_error"], err)
                    maxima["capd_endpoint_width"] = max(
                        maxima["capd_endpoint_width"], right - left
                    )

        lo, hi, cell = bracket(p, k, candidates, EVENT_SCALE)
        a, b = interval(raw["capd_event"])
        if not (D(lo) / EVENT_SCALE <= a <= when <= b <= D(hi) / EVENT_SCALE):
            raise ValueError(f"event enclosures disagree for {p.name} k={k}")
        radius = D(int(SCALE * candidates.radii[-1])) / SCALE
        if (
            not maxima["capd_error_lower"]
            <= maxima["sample_error"]
            <= maxima["capd_error_upper"]
        ):
            raise ValueError("CAPD grid error cross-check failed")
        if maxima["capd_error_upper"] > radius:
            raise ValueError("CAPD sample error estimate exceeds certified radius")
        return {
            "problem": p.name,
            "power": k,
            "steps": n,
            "radius_ticks": int(SCALE * candidates.radii[-1]),
            "bracket": [lo, hi, EVENT_SCALE],
            "event_prefix": cell,
            "capd_event": raw["capd_event"],
            "capd_event_width": str(b - a),
            **{name: str(value) for name, value in maxima.items()},
        }


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lab", required=True, type=Path)
    parser.add_argument("--capd", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    results = {
        "machine": machine(),
        "lab_sha256": sha(args.lab),
        "capd_driver_sha256": sha(args.capd),
        "capd_order": 20,
        "reference": {},
        "grids": [],
    }
    refs, data = {}, {}
    for p in PROBLEMS:
        refs[p.name] = checked_reference(p)
        values, event, delta = refs[p.name]
        results["reference"][p.name] = {
            "event": str(event),
            "endpoint": list(map(str, values[-1])),
            "max_discrepancy": str(delta),
        }
    for p, k, n in inputs():
        raw, timings = capture(args.lab.resolve(), args.capd.resolve(), p, k, n)
        record = analyze(p, k, n, raw, refs[p.name])
        print(p.name, k, f"max error {D(record['sample_error']):.5e}", flush=True)
        results["grids"].append({**record, **timings})
        data[f"{p.name}-{k}"] = raw
    raw_file = args.out / "grids.json.gz"
    raw_file.write_bytes(
        gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
    )
    results["grids_sha256"] = sha(raw_file)
    (args.out / "measurements.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
