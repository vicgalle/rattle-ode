# Extended tests planned on 19 December 2026

The original calculation used the Euler top, Lorenz and Duffing on
short grids. We already know the outcomes for those grids, including
the results for a reference rounded to binary64. We also used logistic
and predator–prey examples while developing the compiler. This note
fixes the additional problems and the rules for the extension before
collecting the new measurements. It is an exploratory stress test.

## Compilation

The [problem definitions](problems.py) give all 12 models, including
their grids. Each time includes all state variables. The new cases are
Van der Pol with $\mu=1000$, Robertson kinetics, SIR, a Kepler orbit with
an inverse-radius variable, the pendulum with sine and cosine variables,
the Hénon–Heiles system and a periodic Brusselator with ten sites and
two species. The stiff cases cover the initial transient only.

* Keep the same grid on refusal. Try (Taylor degree, fractional bits)
  equal to (8, 96), (12, 144), (16, 192) and (20, 224). The bits affect
  the proposed polynomial coefficients and radii. All tests are over
  exact rationals in the checker.
* For every setting, report the first step where a local proposal or
  output boundary fails, or the end of the grid. Distinguish the
  absolute target $10^{-9}$, the absolute score and the planned score
  in local units of floating-point spacing.
* Try to kernel-check at least the first complete proposal per mode
  and model. Keep a separate outcome for generator failure, rejection
  by the checker or resource limits. A later successful retry does not
  turn the original refusal into a success. Report any implementation
  changes needed to complete the suite.
* Compare to independently integrated multiprecision CAPD intervals
  wherever available. Record disagreement and undecided cases.
  The equations and time units in this suite are the specification.
  Physical interpretation of a polynomial lift is a separate issue.

## Sensitivity to the reference

On the original 201 archived trajectories, compare the true error
with the error measured against a rounded reference at $2^j$ times
the largest spacing on the grid, for
$j=-2,-1,0,1,2,3,4,8,12,16,24,32$. Also test those same multiples
of the spacing at each individual coordinate and time. Include
infeasible budgets. Use the same files at all thresholds. Count
pass/fail changes separately from changes in failure location. The
settings are correlated and have no interpretation as a random sample
of problems or production runs.

The original half-spacing experiment motivates this extension.
The extended sweep is a sensitivity analysis on the same data.
