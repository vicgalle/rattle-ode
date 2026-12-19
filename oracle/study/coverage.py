"""Report the first refusal of each proposal, keeping the grid fixed."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import replace
from fractions import Fraction as Q
import io
from pathlib import Path

from problems import ORDERS, SUITE, model
from model import Unresolved, advance, window
from ticks import encode, ulps

MODES = {"fixed": window, "absolute": encode, "ulp": ulps}


def problem(name):
    return replace(model(name), atol=Q(1, 10**9), rtol=Q(0))


def profile(spec):
    name, order, bits, pad, times = spec
    p = problem(name)
    p = replace(p, steps=p.steps * times)
    x, s = p.initial, Q(0)
    outcomes = {}

    def add(mode, j, reason, axis=""):
        outcomes[mode] = {
            "name": name,
            "order": order,
            "bits": bits,
            "padding": "retry" if pad is None else str(pad),
            "mode": mode,
            "steps": p.steps,
            "ok": p.steps if j is None else j - 1,
            "failure": j,
            "axis": axis,
            "status": reason.split(",")[0],
        }

    for j in range(p.steps + 1):
        try:
            if j:
                x, s, _ = advance(p, x, s, order, 2**bits, pad=pad)
        except Unresolved as e:
            for mode in MODES:
                if mode not in outcomes:
                    add(mode, j, str(e))
            break
        for mode, make in MODES.items():
            if mode in outcomes:
                continue
            for i in p.observe:
                try:
                    make(p, x[i], s)
                except Unresolved as e:
                    add(mode, j, str(e), p.variables[i])
                    break
        if len(outcomes) == len(MODES):
            break
    for mode in MODES:
        if mode not in outcomes:
            add(mode, None, "complete")
    return [outcomes[key] for key in MODES]


def run(jobs, pad, names=SUITE, times=1):
    specs = [
        (name, order, bits, pad, times) for name in names for order, bits in ORDERS
    ]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        rows = []
        for group in pool.map(profile, specs):
            first = group[0]
            print(first["name"], first["order"], [r["ok"] for r in group], flush=True)
            rows.extend(group)
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=4)
    padding = parser.add_mutually_exclusive_group()
    padding.add_argument("--pad", type=Q, default=Q(1, 100))
    padding.add_argument(
        "--auto", action="store_true", help="use the compiler’s padding retry"
    )
    parser.add_argument(
        "--times",
        type=int,
        default=1,
        help="extend the horizon this many times on the original mesh",
    )
    parser.add_argument("--only", choices=SUITE, nargs="+")
    args = parser.parse_args()
    if args.times < 1:
        parser.error("--times must be positive")
    args.out.write_text(
        run(args.jobs, None if args.auto else args.pad, args.only or SUITE, args.times)
    )
