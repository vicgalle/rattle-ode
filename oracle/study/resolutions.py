"""Check admissible budgets and witnesses on every archived binary64 file."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from pathlib import Path
import tempfile

from cases import HERE, OUT
from certificate import digest
from ode_oracle import catalog, measure
from resolution import Budgets
from ticks import OVERFLOW, portable_score
from validate import archives
from verify import csv_rows, require, save


def profiles():
    return [Budgets("whole", k) for k in (1, 2, 512, 2**51 - 1)] + [
        Budgets("dyadic", p) for p in range(1, 14)
    ]


def ceiling(score, mode):
    """Project a fine score using only the allowed grid of thresholds."""
    rounded = -(-score // mode.stride) * mode.stride
    return rounded if rounded <= mode.maximum else OVERFLOW


def check(job):
    name, runs, scores, meter, binary = job
    n = len(meter) // 16
    rows = []
    with tempfile.TemporaryDirectory() as work:
        table, trace = Path(work) / "table", Path(work) / "trace"
        for mode in profiles():
            packed = mode.pack(meter)
            expanded = mode.expand(packed)
            require(
                len(packed) == mode.size(n) and len(expanded) == len(meter),
                "wrong size",
            )
            require(mode.pack(expanded) == packed, "unstable budget code")
            if binary:
                table.write_bytes(expanded)
            limited = 0
            changed = 0
            for solver, data in runs.items():
                label = f"{name}, {solver}, {mode}"
                raw, i = portable_score(expanded, data)
                require(raw <= OVERFLOW and i < n, label)
                if binary:
                    trace.write_bytes(data)
                    require(
                        measure(binary, table, trace) == (raw, i),
                        "native mismatch on " + label,
                    )
                original = scores[name, solver]
                expected = ceiling(original, mode)
                require(mode.score(raw) == expected, "wrong budget on " + label)
                # The witness may change when several samples round up to
                # the same budget. It must still refute every smaller one.
                witness, _ = portable_score(
                    meter[16 * i : 16 * i + 16], data[8 * i : 8 * i + 8]
                )
                require(ceiling(witness, mode) == expected, "bad witness on " + label)
                limited += expected == OVERFLOW
                changed += raw != original
            rows.append(
                dict(
                    problem=name,
                    kind=mode.kind,
                    parameter=mode.parameter,
                    width=mode.width,
                    entries=n,
                    bytes=len(packed),
                    sha256=digest(packed),
                    expanded_sha256=digest(expanded),
                    runs=len(runs),
                    over_limit=limited,
                    changed_raw_score=changed,
                )
            )
    return rows


def compute(out, binary, jobs):
    groups = archives(out)
    with (out / "extended_runs.csv").open() as stream:
        scores = {
            (r["problem"], r["solver"]): int(r["result"])
            for r in csv.DictReader(stream)
            if r["mode"] == "ulp"
        }
    require(len(scores) == sum(map(len, groups.values())) == 795, "incomplete run set")
    raw = gzip.decompress((HERE / "data/tables.bin.gz").read_bytes())
    inputs = []
    for name, item in catalog().items():
        info = item["tables"]["ulp"]
        start = info["offset"]
        table = raw[start : start + info["table_bytes"]]
        require(digest(table) == info["table"], "wrong input table for " + name)
        inputs.append((name, groups[name], scores, table, binary))
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        rows = [r for result in pool.map(check, inputs) for r in result]
    count = sum(r["runs"] for r in rows)
    require(count == 795 * len(profiles()), "missing scans")
    readers = "portable and native" if binary else "portable"
    print(f"{count} {readers} scans agree on the allowed budgets and witnesses")
    return {"resolutions.csv": csv_rows(rows)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument(
        "--binary", type=Path, help="also invoke the native Rattle meter"
    )
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    save(args.out, compute(args.out, args.binary, args.jobs), args.write)
