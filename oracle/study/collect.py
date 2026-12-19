"""Collect real solver outputs on the same exact, dyadic output grids.

No solver receives the conformance tables or the accuracy of other runs.
The comparison targets are global sample tolerances chosen independently
of the local step-control settings used below.
"""

import argparse
import gzip
import json
from pathlib import Path
import platform
import struct
import sys
import time

import heyoka as hy
import numpy as np
import scipy
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from certificate import HERE, digest

METHODS = ("RK23", "RK45", "DOP853", "Radau", "BDF", "LSODA")
EXPONENTS = (4, 6, 8, 10, 12, 13)
PROBLEMS = ("top", "lorenz", "duffing")


def scipy_runs(p):
    grid = np.arange(p.steps + 1) * float(p.h)
    args = (p.rhs, (0.0, grid[-1]), list(map(float, p.initial)))
    for method in METHODS:
        for exponent in EXPONENTS:
            result = solve_ivp(
                *args,
                method=method,
                rtol=10.0**-exponent,
                atol=10.0 ** (-exponent - 3),
                t_eval=grid,
            )
            if not result.success or not np.array_equal(grid, result.t):
                raise ValueError(f"{method} failed at 1e-{exponent}")
            yield f"scipy-{method}-{exponent}", result.y.T.astype("<f8").tobytes()


def heyoka_runs(p):
    # The same rational coefficients rounded separately to each precision.
    for fp, label in ((float, "f64"), (np.longdouble, "ext"), (hy.real128, "f128")):

        def cast(q):
            return fp(q.numerator) / fp(q.denominator)

        variables = hy.make_vars(*p.variables)
        if len(p.variables) == 1:
            variables = [variables]
        grid = [fp(j) * cast(p.h) for j in range(p.steps + 1)]

        def expression(row):
            expr = 0
            for c, *idx in row:
                term = hy.expression(cast(c))
                for i in idx:
                    term = term * variables[i]
                expr = term if isinstance(expr, int) else expr + term
            return expr

        system = [
            (v, expression(row)) for v, row in zip(variables, p.field, strict=True)
        ]
        for exponent in (10, 14, 18, 24, 32):
            for high in (False, True):
                sim = hy.taylor_adaptive(
                    system,
                    state=list(map(cast, p.initial)),
                    fp_type=fp,
                    tol=fp(1) / fp(10**exponent),
                    high_accuracy=high,
                )
                answer = sim.propagate_grid(grid)
                if answer[0] != hy.taylor_outcome.time_limit:
                    raise ValueError(f"heyoka stopped early: {answer[0]}")
                values = np.asarray(answer[-1], dtype="<f8")
                yield (
                    f"heyoka-{label}-{exponent}-{'high' if high else 'std'}",
                    values.tobytes(),
                )


def archive(folder, extra=False):
    from problems import SUITE, model

    folder.mkdir(parents=True, exist_ok=True)
    records = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "heyoka": hy.__version__,
        "machine": platform.machine(),
        "longdouble_digits": np.finfo(np.longdouble).nmant + 1,
        "outputs": [],
    }
    states = json.loads(
        gzip.decompress(
            (HERE.parent / "experiments/results/grids.json.gz").read_bytes()
        )
    )
    raw = bytearray()
    for name in SUITE[len(PROBLEMS) :] if extra else PROBLEMS:
        p = model(name)

        def save(label, data):
            if (
                len(data) != 8 * (p.steps + 1) * len(p.variables)
                or not np.isfinite(np.frombuffer(data, "<f8")).all()
            ):
                raise ValueError("unexpected time grid or nonfinite data")
            records["outputs"].append(
                {
                    "problem": name,
                    "solver": label,
                    "bytes": len(data),
                    "sha256": digest(data),
                }
            )
            raw.extend(data)

        start = time.perf_counter()
        if not extra:
            k = p.h.denominator.bit_length() - 1
            exact = states[f"{name}-{k}"]["states"]
            save(
                "rattle-rk4",
                b"".join(struct.pack("<Q", b) for row, _ in exact for b in row),
            )
        for label, data in scipy_runs(p):
            save(label, data)
        for label, data in heyoka_runs(p):
            save(label, data)
        print(f"{name} captured, {time.perf_counter()-start:.1f} s", flush=True)
    (folder / "traces.f64.gz").write_bytes(gzip.compress(bytes(raw), mtime=0))
    (folder / "traces.json").write_text(json.dumps(records, indent=2) + "\n")
    print(f"Recorded {len(records['outputs'])} traces.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--extra", action="store_true", help="the other nine models")
    args = parser.parse_args()
    archive(args.folder, args.extra)
