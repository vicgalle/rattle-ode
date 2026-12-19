"""Replay the exploratory equal-width comparison at one ULP.

A conventional 64+g bit reference keeps the sign and 11 exponent bits,
adding g fraction bits. Give the comparison the exact scale of the
solution and use rational arithmetic. The constructed apex case stays
separate from the 12 grids and all setting counts.
"""

import argparse
from collections import defaultdict
import csv
from fractions import Fraction as Q
from pathlib import Path
import tempfile

from cases import HERE, OUT, floats
from certificate import digest
from model import directed, rank
from reference import parse_mp
from validate import archives
from verify import csv_rows, require, save, spacing

# Position at t = 0 and 1 from Radau on examples/apex.json, in binary64.
APEX = bytes.fromhex("000000000000a83cffffffffffffef3f")
MODES = [("nearest", g) for g in range(14)] + [("odd", 1), ("odd", 2)]
EXPONENTS = (10, 14, 18, 24, 32)


def rounded(x, step, mode):
    a = x / step
    if mode == "nearest":
        return round(a) * step
    if mode != "odd":
        raise ValueError(mode)
    if a.denominator == 1:
        return x
    # Of the two enclosing integers, choose the odd one, also for x < 0.
    return (a.numerator // a.denominator | 1) * step


def window(y, unit):
    return directed(y - unit, True), directed(y + unit, False)


def cutoff_pairs(intervals, mode=None, g=0):
    """Both endpoints must give the same cutoffs and stored value."""
    result = []
    for a, b in intervals:
        unit = spacing(a)
        require(unit == spacing(b), "ambiguous exact scale")
        if mode:
            step = unit / (1 << g)
            a, b = rounded(a, step, mode), rounded(b, step, mode)
            require(a == b, "ambiguous rounded reference")
        pair = window(a, unit)
        require(pair == window(b, unit), "ambiguous one-ULP cutoffs")
        result.append(pair)
    return result


def first(words, pairs):
    for i, (x, (a, b)) in enumerate(zip(words, pairs, strict=True)):
        if not a <= x <= b:
            return i
    return len(words)


def sweep(name, outcomes):
    """Loosest passing tolerance in each recorded heyoka configuration."""
    groups = defaultdict(dict)
    for solver, test in outcomes.items():
        if solver.startswith("heyoka-"):
            _, precision, j, accuracy = solver.split("-")
            groups[precision, accuracy][int(j)] = test
    require(len(groups) == 6, "incomplete precision / accuracy setting list")
    for (precision, accuracy), records in sorted(groups.items()):
        require(tuple(sorted(records)) == EXPONENTS, "tolerance sweep")
        row = dict(problem=name, precision=precision, accuracy=accuracy)
        for key in ("exact", "nearest64", "nearest65", "nearest66", "odd65", "odd66"):
            row[key] = next((j for j in EXPONENTS if records[j][key]), "-")
        yield row


def compute(out):
    summary, cases, choices = [], [], []
    with (out / "one_ulp_runs.csv").open() as f:
        saved = {
            (r["problem"], r["solver"]): (int(r["index"]), int(r["proxy_index"]))
            for r in csv.DictReader(f)
        }
    runs = archives(out)
    require(sum(map(len, runs.values())) == len(saved) == 795, "run count")
    for name, group in runs.items():
        intervals, _ = parse_mp(out / "extended-mp" / (name + ".gz"))
        n = len(intervals)
        exact = cutoff_pairs(intervals)
        by_file = defaultdict(list)
        for solver, blob in group.items():
            require(len(blob) == 8 * n, "wrong grid size")
            by_file[blob].append(solver)
        distinct = {}
        outcomes = {}
        for data, aliases in by_file.items():
            keys = list(map(rank, floats(data)))
            i = first(keys, exact)
            for alias in aliases:
                require(
                    saved[name, alias][0] == i,
                    "CAPD-MP disagrees with certified reader",
                )
                outcomes[alias] = {"exact": i == n}
            distinct[digest(data)] = (keys, i, aliases)
        require(len(distinct) == len(by_file), "duplicate digest")
        for mode, g in MODES:
            pairs = cutoff_pairs(intervals, mode, g)
            record = dict(
                problem=name,
                mode=mode,
                bits=64 + g,
                entries=n,
                different_tests=sum(a != b for a, b in zip(pairs, exact, strict=True)),
                files=len(distinct),
                false_pass=0,
                false_fail=0,
                delayed=0,
                earlier=0,
            )
            for sha, (keys, i, aliases) in distinct.items():
                j = first(keys, pairs)
                for alias in aliases:
                    if mode == "nearest" and g == 0:
                        require(saved[name, alias][1] == j, "nearest baseline changed")
                    outcomes[alias][f"{mode}{64+g}"] = j == n
                if i == j:
                    continue
                if max(i, j) == n:
                    label = "false_pass" if j == n else "false_fail"
                    cases.append(
                        dict(
                            problem=name,
                            sha256=sha,
                            mode=mode,
                            bits=64 + g,
                            outcome=label,
                            index=i,
                            proxy_index=j,
                            settings=" ".join(aliases),
                        )
                    )
                else:
                    label = "delayed" if j > i else "earlier"
                record[label] += 1
            summary.append(record)
        choices.extend(sweep(name, outcomes))
    require(len(choices) == 72, "missing sweeps")
    for field in ("nearest64", "nearest65", "nearest66", "odd65", "odd66"):
        different = sum(c[field] != c["exact"] for c in choices)
        print(f"{field} changes {different} of {len(choices)} tolerance choices")
    return {
        "guards.csv": csv_rows(summary),
        "guard_cases.csv": csv_rows(cases),
        "settings.csv": csv_rows(choices),
    }


def apex(solve_again, proof):
    """Stress the first gap above 1 with a separate constant-acceleration IVP."""
    u = Q(2) ** -52
    a, b = map(Q, floats(APEX))
    y = 1 + 3 * u / 4
    require(
        a == 3 * u / 4 and b == 1 - u / 2 and abs(y - b) == 5 * u / 4, "apex trajectory"
    )
    require(
        rounded(y, u / 2, "odd") == 1 + u / 2 and rounded(y, u / 4, "odd") == y,
        "apex rounding",
    )
    require(abs(rounded(y, u / 2, "odd") - b) == u, "apex false pass")
    if solve_again:
        from solve_ivp import solve, Model

        model = Model.load(HERE / "examples/apex.json")
        data = solve(model, "Radau", 1e-10, 1e-13)
        require(data == APEX, f"Radau output differs from archive: {data.hex()}")
    if proof:
        from certificate import manifest, verify
        from recheck import apex_proof

        with tempfile.TemporaryDirectory() as work:
            source = manifest(Path(work))
            source.write_text(apex_proof())
            verify(source)
        print("AnTT accepted the apex file and the round-to-odd false pass.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--solve", action="store_true", help="also reproduce the apex run with SciPy"
    )
    parser.add_argument(
        "--proof", action="store_true", help="check the separate apex case with AnTT"
    )
    args = parser.parse_args()
    apex(args.solve, args.proof)
    save(args.out, compute(args.out), args.write)
