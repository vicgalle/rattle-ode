"""Example adapter from SciPy's solve_ivp to the ODE oracle trace format."""

import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from model import Model


def solve(p, method, rtol, atol):
    # The mathematical problem uses exact j*h. The call to SciPy uses
    # the nearest binary64 time at every requested grid point.
    grid = np.array([float(j * p.h) for j in range(p.steps + 1)])
    answer = solve_ivp(
        p.rhs,
        (0.0, grid[-1]),
        list(map(float, p.initial)),
        t_eval=grid,
        method=method,
        rtol=rtol,
        atol=atol,
    )
    if not answer.success or not np.array_equal(grid, answer.t):
        raise RuntimeError(answer.message)
    return answer.y[list(p.observe), :].T.astype("<f8").tobytes()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("problem", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--method", default="DOP853")
    parser.add_argument("--rtol", type=float, default=1e-12)
    parser.add_argument("--atol", type=float, default=1e-15)
    args = parser.parse_args()
    args.output.write_bytes(
        solve(Model.load(args.problem), args.method, args.rtol, args.atol)
    )
