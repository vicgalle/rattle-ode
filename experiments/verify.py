"""Recompute the study from the recorded native outputs, using just Python.

This checks the numerical data, generated source digests and summaries.
For a fresh check by both kernels run recheck.py --study.
"""

import argparse
import csv
from decimal import Decimal as D, localcontext
import gzip
import hashlib
import io
import json
from pathlib import Path
from statistics import median

import accuracy
from measure import analyze, from_bits, interval, sha
from proofs import EVENT_SCALE, LIMIT, TOLERANCE, inputs, proposal
from certificates import DENOMINATOR, render, ticks
from reference import checked_reference
from witnesses import PROBLEMS, SCALE, bracket, trace


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def sample(values, count):
    require(
        len(values) == count and all(type(v) is int and v > 0 for v in values),
        f"expected {count} positive timing samples",
    )
    return D(median(values))


def check_proof(check, source, repeats):
    code = source.encode()
    require(check["bytes"] == len(code), "wrong module size")
    require(
        check["source_sha256"] == hashlib.sha256(code).hexdigest(),
        "recorded result is for a different module",
    )
    require(check["verdict"] == "accepted", "unsuccessful proof")
    for key in ("declarations", "kernel_steps", "kernel_peak_bytes"):
        require(check[key] > 0, f"invalid {key}")
    for key in ("wall_ns", "module_us", "kernel_us"):
        sample(check[key], repeats)
    for kernel, module, wall in zip(
        check["kernel_us"], check["module_us"], check["wall_ns"], strict=True
    ):
        require(
            kernel <= module and module * 1000 <= wall, "inconsistent phase timings"
        )


def validate_guide(p, row, event, repeats):
    expected, code = accuracy.proposal(p)
    for key, value in expected.items():
        require(value == row[key], f"{p.name}: inconsistent guide {key}")
    sample(row["proposal_ns"], repeats)
    check_proof(row["check"], code, repeats)
    a, b, d = row["bracket"]
    require(D(a) / d <= event <= D(b) / d, "guide event/reference mismatch")
    r = row["radius_ticks"]
    scale = D(accuracy.RATIO_LOW.numerator) / accuracy.RATIO_LOW.denominator
    cap = D(accuracy.RATIO_HIGH.numerator) / accuracy.RATIO_HIGH.denominator
    for coarse, fine in zip(row["grids"], row["grids"][1:]):
        x, y = coarse["gap_ticks"], fine["gap_ticks"]
        require(coarse["steps"] * 2 == fine["steps"], "wrong refinement pair")
        require(
            scale * (y + r) <= x - r and x + r <= cap * (y - r),
            "refinement outside the proved band",
        )
    return row["grids"], row["radius_ticks"]


def horizon(p, k, row, marked, repeats):
    last = row["last"]
    require((p.name, k) == (row["problem"], row["power"]), "horizon key mismatch")
    data = trace(p, k, last + 1)
    require(len(data.radii) == last + 2, "horizon data incomplete")
    require(
        max(data.radii[:-1]) <= TOLERANCE < data.radii[-1], "incorrect stopping step"
    )
    require(
        [ticks(x) for x in data.radii[-2:]] == [row["last_ticks"], row["next_ticks"]],
        "horizon radius mismatch",
    )
    check_proof(
        row["check"], render(p, k, data, event=False, tolerance=TOLERANCE), repeats
    )
    check_proof(
        marked["check"],
        render(p, k, data, event=False, tolerance=TOLERANCE, states=True),
        repeats,
    )
    return D(last) / 2**k


def first_violation(guide, radius, raw):
    """Check the first violation and the preceding prefix with CAPD too."""
    first = guide["first"]
    if not first:
        require(guide["verdict"] == "meets", "missing first violation")
        return ["", "", "", ""]
    step, index = first["step"], first["index"]
    require(0 < step <= guide["steps"], "invalid first violation")
    previous = D(first["prior_ticks"] + radius) / SCALE
    lower = D(first["gap_ticks"] - radius) / SCALE
    require(
        previous <= accuracy.TARGET < lower, "guide does not separate first violation"
    )
    for j in range(step + 1):
        words, intervals = raw["states"][j]
        for i, word in enumerate(words):
            y = D.from_float(from_bits(word))
            a, b = interval(intervals[2 * i : 2 * i + 2])
            if j < step:
                require(
                    max(b - y, y - a) <= accuracy.TARGET, "CAPD prefix not conclusive"
                )
            elif i == index:
                require(
                    max(a - y, y - b) > accuracy.TARGET,
                    "CAPD did not confirm first witness",
                )
        if j == step:
            require(0 <= index < len(words), "invalid witness index")
    return [step, index, previous, lower]


def compare_modes(base, marked):
    for key in base:
        if key not in {"check", "proposal_ns"}:
            require(base[key] == marked[key], f"checkpoint result changed: {key}")


def summarize(
    p,
    k,
    n,
    measured,
    proof,
    limit,
    marked,
    marked_limit,
    guide,
    guide_radius,
    raw,
    ref,
    repeats,
):
    compare_modes(proof, marked)
    compare_modes(limit, marked_limit)
    replay = analyze(p, k, n, raw, ref)
    for key, expected in replay.items():
        require(measured[key] == expected, f"{p.name} 2^-{k} mismatch in {key}")
    for key in ("problem", "power", "steps", "radius_ticks", "bracket", "event_prefix"):
        require(replay[key] == proof[key], f"{p.name} 2^-{k} unmatched {key}")
    require(
        (guide["problem"], guide["power"], guide["steps"]) == (p.name, k, n),
        "guide compared to the wrong grid",
    )
    data, source = proposal(p, k, n)
    check = proof["check"]
    check_proof(check, source, repeats)
    fast = marked["check"]
    check_proof(fast, render(p, k, data, denominator=EVENT_SCALE, states=True), repeats)
    require(
        ticks(data.radii[proof["event_prefix"]]) == proof["event_radius_ticks"],
        "invalid event budget",
    )
    if k == p.power:
        # The public API returns picosecond-denominator fractions.
        # The sweep searches on a finer decimal mesh.
        a, b, _ = bracket(p, k, data, DENOMINATOR)
        render(p, k, data, library=True, states=True)
        require(
            D(a) / DENOMINATOR <= ref[1] <= D(b) / DENOMINATOR, "API event mismatch"
        )

    runs = measured["batch_runs"]
    require(runs == max(1, 1_000_000 // n), "native batch size mismatch")
    native_us = sample(measured["batch_ns"], 9) / (runs * 1000)
    require(
        all(
            g >= f
            for g, f in zip(
                measured["capd_grid_ns"], measured["capd_flow_ns"], strict=True
            )
        ),
        "inconsistent CAPD timings",
    )
    capd = {
        key + "_ms": sample(measured[key + "_ns"], 9) / 10**6
        for key in ("capd_flow", "capd_grid", "capd_event")
    }
    rad = D(proof["radius_ticks"]) / SCALE
    lower = D(guide["gap_ticks"] - guide_radius) / SCALE
    upper = D(guide["gap_ticks"] + guide_radius) / SCALE
    error = D(replay["sample_error"])
    require(0 < lower <= error <= upper <= rad, "two-sided error cross-check failed")
    if guide["verdict"] == "meets":
        require(
            D(replay["capd_error_upper"]) <= accuracy.TARGET,
            "CAPD did not confirm the sample bound",
        )
        require(upper <= accuracy.TARGET, "false positive accuracy result")
    else:
        require(
            D(replay["capd_error_lower"]) > accuracy.TARGET,
            "CAPD did not confirm the violation",
        )
        require(
            guide["verdict"] == "exceeds" and lower > accuracy.TARGET, "false rejection"
        )
    step, index, prior, witness = first_violation(guide, guide_radius, raw)
    lo, hi, scale = proof["bracket"]
    require(scale == EVENT_SCALE, "event denominator mismatch")
    return {
        "problem": p.name,
        "power": k,
        "steps": n,
        "step": D(1) / 2**k,
        "max_sample_error_estimate": error,
        "within_1e-9": guide["verdict"],
        "max_sample_error_lower": lower,
        "max_sample_error_upper": upper,
        "witness_step": guide["witness_step"],
        "witness_index": guide["witness_index"],
        "first_violation_step": step,
        "first_violation_index": index,
        "prior_error_upper": prior,
        "first_error_lower": witness,
        "tube_radius": rad,
        "radius_over_estimate": f"{rad / error:.5f}",
        "endpoint_error_estimate": replay["endpoint_error"],
        "event_lo": D(lo) / scale,
        "event_hi": D(hi) / scale,
        "event_width": D(hi - lo) / scale,
        "last_within_1e-6": limit["last"],
        "last_time": horizon(p, k, limit, marked_limit, repeats),
        "horizon_check_s": sample(limit["check"]["wall_ns"], repeats) / 10**9,
        "marked_horizon_check_s": sample(marked_limit["check"]["wall_ns"], repeats)
        / 10**9,
        "native_us": f"{native_us:.6f}",
        "proposal_ms": sample(proof["proposal_ns"], repeats) / 10**6,
        "check_s": sample(check["wall_ns"], repeats) / 10**9,
        "check_min_s": D(min(check["wall_ns"])) / 10**9,
        "check_max_s": D(max(check["wall_ns"])) / 10**9,
        "module_s": sample(check["module_us"], repeats) / 10**6,
        "kernel_s": sample(check["kernel_us"], repeats) / 10**6,
        "marked_proposal_ms": sample(marked["proposal_ns"], repeats) / 10**6,
        "marked_check_s": sample(fast["wall_ns"], repeats) / 10**9,
        "marked_check_min_s": D(min(fast["wall_ns"])) / 10**9,
        "marked_check_max_s": D(max(fast["wall_ns"])) / 10**9,
        "marked_module_s": sample(fast["module_us"], repeats) / 10**6,
        "marked_kernel_s": sample(fast["kernel_us"], repeats) / 10**6,
        **capd,
        **{
            key: replay[key]
            for key in (
                "capd_error_lower",
                "capd_error_upper",
                "capd_grid_width",
                "capd_event_width",
            )
        },
    }


def verify(out):
    def load(stem):
        return json.loads((out / (stem + ".json")).read_text())

    main, direct, aux = load("measurements"), load("proofs"), load("accuracy")
    marked = load("checkpoints")
    require(
        marked["state_checkpoints"] is True and not direct.get("state_checkpoints"),
        "wrong checkpoint mode",
    )
    for key in ("repeats", "step_limit", "tolerance"):
        require(direct[key] == marked[key], f"inconsistent {key}")
    require(
        aux["ratio"] == [str(accuracy.RATIO_LOW), str(accuracy.RATIO_HIGH)],
        "changed refinement bounds",
    )
    require(main["capd_order"] == 20, "unexpected CAPD order")
    require(direct["step_limit"] == aux["step_limit"] == LIMIT, "changed proof budget")
    require(direct["tolerance"] == str(TOLERANCE), "changed tolerance")
    require(direct["repeats"] > 0, "no proof repetitions")
    require(aux["repeats"] > 0, "no guide repetitions")
    require(aux["target"] == str(accuracy.TARGET), "changed grid accuracy target")
    require(
        (aux["digits"], aux["order"], aux["extra"])
        == (accuracy.DIGITS, accuracy.ORDER, accuracy.EXTRA),
        "changed guide settings",
    )
    raw_file = out / "grids.json.gz"
    require(sha(raw_file) == main["grids_sha256"], "raw data digest mismatch")
    raw = json.loads(gzip.decompress(raw_file.read_bytes()))
    require(
        set(raw) == {f"{p.name}-{k}" for p, k, n in inputs()}, "wrong set of raw grids"
    )

    references = {}
    guides = []
    for p, row in zip(PROBLEMS, aux["guides"], strict=True):
        refs = checked_reference(p)
        values, when, delta = refs
        expected = {
            "event": str(when),
            "endpoint": list(map(str, values[-1])),
            "max_discrepancy": str(delta),
        }
        require(
            main["reference"][p.name] == expected,
            f"{p.name} numerical reference changed",
        )
        references[p.name] = refs
        coarse, radius = validate_guide(p, row, when, aux["repeats"])
        guides.extend((grid, radius) for grid in coarse)
        print(f"{p.name} reference and guide checked", flush=True)

    rows = []
    words = 0
    for (p, k, n), m, proof, limit, fast, fast_limit, (grid, radius) in zip(
        inputs(),
        main["grids"],
        direct["grids"],
        direct["horizons"],
        marked["grids"],
        marked["horizons"],
        guides,
        strict=True,
    ):
        rows.append(
            summarize(
                p,
                k,
                n,
                m,
                proof,
                limit,
                fast,
                fast_limit,
                grid,
                radius,
                raw[f"{p.name}-{k}"],
                references[p.name],
                direct["repeats"],
            )
        )
        words += (n + 1) * len(p.initial)
    print(
        f"Checked {len(rows)} grids, {words} binary64 samples, all event and error bounds, "
        "and all timed module digests."
    )
    return rows


def summary_csv(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, default=Path(__file__).resolve().parent / "results"
    )
    parser.add_argument(
        "--write", action="store_true", help="regenerate summary.csv after validation"
    )
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 110
        rows = verify(args.out)
    table = summary_csv(rows)
    target = args.out / "summary.csv"
    if args.write:
        target.write_text(table)
    elif not target.exists() or target.read_text() != table:
        raise ValueError("missing or stale summary.csv; regenerate with --write")
    print("summary.csv agrees with the raw results.")


if __name__ == "__main__":
    main()
