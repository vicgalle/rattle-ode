# ODE solvers for Rattle

Solve $y' = f(y)$ in [Rattle](https://github.com/anthropics/rattle/tree/main/rattle)
and use [AnTT](https://github.com/anthropics/rattle/tree/main/antt) to
prove how far the computed answer can be from the true solution.

[Try the proofs](#try-the-proofs) · [Test another solver](oracle/README.md) · [Compare solvers](#compare-the-solvers) · [Scientific examples](#can-you-prove-that-a-run-missed-its-target) · [Experiments](experiments/README.md) · [Proof guide](THEOREMS.md) · [What is verified](VERIFICATION.md)

## Certified solutions

How close is the answer to $y(1)$? For $y'=y$ starting at 1, you can ask
RK4 for a value with an absolute error of at most $10^{-10}$.

```rust
use core::num::MaybeNan;

let answer = odefloat::rk4_growth(256, MaybeNan::new(1.0e-10));
```

The result is `Some((2.718281828453785, 1.4551915228366852e-11))`.
The second number is a **proved error bound**, including 64-bit roundoff.
For any successful call to the four functions below, the [guarantee](analysis/src/Certification.antt#L153) is

$$
\lvert \text{value} - y(nh) \rvert \le \text{radius} \le \text{tolerance}.
$$

Each function takes a step count $n$ and an absolute tolerance. The initial
value is 1. Choose any grid point from $t=0$ through $t=1$.

| Function in `odefloat` | Equation | Step size | Radius after $n$ steps |
| --- | --- | --- | --- |
| [`midpoint_growth`](fp/src/certified.rt#L46) | $y'=y$ | $1/256$ | $n \cdot 2^{-24}$ |
| [`rk4_growth`](fp/src/certified.rt#L55) | $y'=y$ | $1/256$ | $n \cdot 2^{-44}$ |
| [`dp5_growth`](fp/src/certified.rt#L64) | $y'=y$ | $1/128$ | $n \cdot 2^{-48}$ |
| [`rk4_quadratic`](fp/src/certified.rt#L73) | $y'=-y^2$ | $1/256$ | $n \cdot 2^{-43}$ |

Ask for $10^{-12}$ instead and `rk4_growth(256, …)` returns `None` before
taking a step. The proof cannot certify that tolerance on this grid.
For the same endpoint, `dp5_growth(128, …)` succeeds. Requests outside the
grid and nonfinite tolerances also return `None`.

The [general theorems](THEOREMS.md#fixed-step-error-and-convergence) apply
to other equations once you establish the bounds they require.

## What happens if you halve the step size?

With classical RK4, halving the step divides the truncation term in the
error bound by 16. It also doubles the roundoff term. This comparison
holds when the constants $C$ and $\rho$ stay the same.

The [RK4 theorem](analysis/src/RK4.antt#L113) applies to any $f$ with
Lipschitz constant $L \gt 0$. Start from the exact initial value and take
$n$ steps of size $h \gt 0$. If the two bounds below hold at each step,
then for $nh \le T$ we have

$$
\lVert y_n - y(nh) \rVert
\le \frac{e^{LT}-1}{L}
\left(C h^4 + \frac{\rho}{h}\right).
$$

- **Truncation.** Starting on the true solution, one RK4 step in exact
  arithmetic misses the next solution value by at most $C h^5$.
- **Roundoff.** Starting at the computed value, the floating-point step
  differs from the exact-arithmetic RK4 step by at most $\rho$.

The [formal order proof](analysis/src/OrderFour.antt#L45) checks the Taylor
coefficients through degree four for a general field. Bounding the remaining
terms gives the constant $C$ for your equation. In exact arithmetic,
$\rho = 0$ and [the error tends to zero](analysis/src/RK4.antt#L101)
as $h$ shrinks, provided the same $C$ works across refinements.

## Compare the solvers

Each solver name links to its proof. Write $A(L,T) = (e^{LT}-1)/L$ for
the factor in the RK4 bound above. The first three rows give the global
error $E_n$ in exact arithmetic under the same assumptions, with local
error at most $Ch^{p+1}$ for order $p$. Dormand–Prince also uses the
[scaling law for negative coefficients](analysis/src/DormandPrince.antt#L30).

| Solver | Step | Order | Key result |
| --- | --- | ---: | --- |
| [Midpoint](analysis/src/Midpoint.antt#L76) | Fixed, explicit | 2 | $E_n \le A(L,T) C h^2$ |
| [Classical RK4](analysis/src/RK4.antt#L87) | Fixed, explicit | 4 | $E_n \le A(L,T) C h^4$ |
| [Dormand–Prince 5](analysis/src/DormandPrince.antt#L138) | Fixed, explicit | 5 | $E_n \le A(6L,T) C h^5$ |
| [Midpoint/Euler](analysis/src/Adaptive.antt#L91) | Adaptive, explicit | 2(1) | $E(t) \le A(K,t)(CH^2+\rho/q)$ |
| [Dormand–Prince 5(4)](analysis/src/Adaptive.antt#L91) | Adaptive, explicit | 5(4) | $E(t) \le A(K,t)(CH^5+\rho/q)$ |
| [Velocity Verlet](analysis/src/Verlet.antt#L57) | Fixed, explicit | 2 | For $q''=a(q)$, a step of $-h$ exactly undoes a step of $h$ in exact arithmetic. |
| [Backward Euler (Picard)](analysis/src/Implicit.antt#L23) | Fixed, implicit | 1 | With contraction factor $r \lt 1$, the distance to the fixed point after $m \ge 1$ iterations satisfies $d_m \le r^m d_0$. |
| [Backward Euler (linear decay)](analysis/src/Implicit.antt#L171) | Fixed, implicit | 1 | For $y'=-\lambda y$ with $\lambda h \ge 0$, the step factor satisfies $0 \le 1/(1+\lambda h) \le 1$. |

For adaptive methods, the order in parentheses belongs to the second
estimate. The [adaptive theorem](THEOREMS.md#adaptive-integration) bounds
the error $E(t)$ at the **returned time**. Each passing step of size
$s \in [q,H]$ must amplify distances by at most $e^{Ks}$, with truncation
error at most $Cs^{p+1}$ and roundoff at most $\rho$. Here $K \gt 0$ is
the stability rate and $q \gt 0$ is one tick.

## Test another solver

When you test a solver against a file of doubles, the reference has
already been rounded. That can change the answer. In a Van der Pol run,
the last velocity looks exactly 256 floating-point spacings from a
nearest double. Its error against the real solution is between 256.304
and 256.305 spacings.

The [ODE test oracle](oracle/README.md) checks output from any language.
It can report the first value that misses a target, measure the largest
error on the grid, or prove that **no binary64 file** can meet a
proposed tolerance. The [12 packaged problems](oracle/data/catalog.json)
include Robertson kinetics, a Kepler orbit and a 20-variable
reaction–diffusion system.

[Try the Van der Pol example](oracle/README.md#try-it) with just
Python. A verified Rattle reader is available on x86-64 Linux. To share
a result, use [`attest`](oracle/README.md#publish-a-checkable-result)
to generate a proof for the actual file, including the budgets where
a test against a rounded reference would give the wrong verdict.

For a [one-ULP regression test](oracle/README.md#find-the-first-error-over-one-ulp),
the reader needs just 65 bits per sample. If you already distribute a
nearest double for each sample, two extra bits per double suffice.
Both widths are [optimal](THEOREMS.md#how-much-information-does-a-test-need)
for independent entries in the worst case. In the [study](oracle/study/README.md),
testing against nearest doubles alone let 15 of 624 distinct files
pass incorrectly and hid the first failure in 137 others. It also
[changed which solver tolerance passed](oracle/study/README.md#which-settings-would-you-pick)
in 18 of 72 sweeps of heyoka settings.

You can also [choose the ULP budgets](oracle/README.md#choose-the-ulp-budgets)
you want to test. A 65-bit entry can handle every integer threshold
from zero to 512 ULP. For sixteenths of a ULP, use 69 bits. Either
way, the same table works for future runs of the solver.

## Try the proofs

You can check the proofs and run the numerical examples with AnTT alone.
The commands below use the tested Rattle revision. Keep the library in
`rattle/examples/ode` so the proof files can find Rattle's arithmetic libraries.

```sh
git clone https://github.com/anthropics/rattle.git
cd rattle
git checkout 3237c1496bb7566637d2bacf51c67d8c984d4e56
git clone https://github.com/vicgalle/rattle-ode.git rattle/examples/ode
(cd antt && cargo build --release -p antt)
python3 rattle/examples/ode/tools/check.py --examples
```

AnTT checks the numerical proofs. The [native build](#build-and-test)
also checks the Rattle implementations against their contracts. The [verification guide](VERIFICATION.md)
explains how the two checks fit together.

### Exponential growth

Take $y' = y$ with $y(0) = 1$. Here we know the solution $y(t)=e^t$,
so we can measure the error at every step. The `Growth` line prints
three approximations to $e$.

| Method | Steps | Value at $t = 1$ | Absolute error at every step |
| --- | ---: | --- | --- |
| [Midpoint](analysis/src/RoundedRun.antt#L203) | 256 | 2.7182749357407454 | $\le 2^{-16}$ |
| [Classical RK4](analysis/src/RoundedRun.antt#L208) | 256 | 2.718281828453785 | $\le 2^{-36}$ |
| [Dormand–Prince 5](analysis/src/RoundedRun.antt#L213) | 128 | 2.7182818284590637 | $\le 2^{-41}$ |

For RK4, the [exact-arithmetic proof](analysis/src/Growth.antt#L110) gives
$L=1$ and $C=e$ on $[0,1]$. The IEEE 754 binary64 proof gets a tighter bound by
comparing each [rounded step](analysis/src/Stages.antt) directly with
the exact flow from the same input. It proves that all 256 results are
finite and within $2^{-36}$ of the solution.

### The same calculation in Rattle

Add `"//examples/ode:steppers"` and `"//examples/ode/fp:odefloat"` to
your [Bazel target's dependencies](lab/BUILD.bazel). The first provides
the solvers. The second handles 64-bit floating-point arithmetic.

`Growth` supplies the derivative $f(y) = y$. We start at 1 and take
256 steps of size $1/256$.

```rust
use core::num::MaybeNan;
use odefloat::{Growth, Real, Scalar};
use steppers::{Classical, integrate};

fn growth_at_one() -> Real {
    let one = MaybeNan::new(1.0);
    let h = one / MaybeNan::new(256.0);
    let system = Scalar { field: Growth, step: h };
    integrate(&Classical(system), one, 256)
}
```

[`Classical`](src/fixed.rt) selects RK4. To try midpoint on the same
grid, replace `Classical` with `Midpoint` in the import and the call.

## Use your own equation

For a scalar equation, implement [`Field`](fp/src/lib.rt#L20). Its `eval`
method computes the derivative and its ghost function `rhs` describes the
calculation to AnTT. Pass your field to `Scalar` in place of `Growth`.

For a worked nonlinear example, follow the proof of $y'=-y^2$ from $y(0)=1$.

1. [`Quadratic`](fp/src/certified.rt#L35) implements the derivative in Rattle.
2. [`QuadraticField`](analysis/src/QuadraticField.antt) bounds the field
   and its rounding error over the range of inputs the solver uses.
3. [`Quadratic.certified`](analysis/src/Quadratic.antt#L199) proves that
   the RK4 iterates stay in range and within $2^{-35}$ of $1/(1+t)$
   at every step through $t=1$ with $h=1/256$.

To return a certified radius for your own equation, see
[how to prove a budget](THEOREMS.md#certified-fixed-step-solutions).
The generic `integrate_with_budget` function checks the requested tolerance.
You supply the proof that your budget covers the numerical error.

For a **polynomial system**, you can work directly with the rounded
trajectory, even when you have no formula for the solution. Follow the
[walkthrough](THEOREMS.md#adding-a-polynomial-problem) to specify the
equations and check a particular run.

## Adaptive steps

[`Adaptive`](fp/src/lib.rt#L94) compares two estimates of the next value.
Set `fifth` to `true` for Dormand–Prince 5(4) or `false` for midpoint/Euler
2(1). If the estimates differ by more than the tolerance, the solver tries
a shorter step.

[`adaptive`](src/lib.rt#L155) returns `(elapsed, value)`. If even one tick
fails the test, it stops at the last accepted state. **Check `elapsed`**
before using `value` as the answer at the requested time.

For [exponential growth](lab/src/main.rt#L124), a tick lasts $1/1024$ time
units. The [binary64 proof](analysis/src/AdaptiveGrowth.antt#L146) covers
any initial step size and any target through tick 1,024. Both solvers reach
the target. Midpoint/Euler at tolerance $2^{-16}$ has absolute error at most
$2^{-15}$, and Dormand–Prince at tolerance $2^{-32}$ has error at most $2^{-30}$.

Why does the equation matter? In [a counterexample](analysis/src/BlindSpot.antt),
the derivative vanishes at every sampled time. Both adaptive solvers accept
a step at zero tolerance and return 0. The exact answer is 17.

## Can you prove that a run missed its target?

Suppose you need **every coordinate at every sample** to be accurate to
$10^{-9}$. A large error bound leaves the question open. A lower bound
can show where a run actually fails.

We checked classical RK4 on five grids for each of three systems. Here
is what happens on the grids used in the [lab](lab/src/main.rt). The
intervals enclose the *largest absolute error*, including roundoff.

| Problem | Steps | Proved range of the largest error | Meets $10^{-9}$? |
| --- | ---: | --- | --- |
| [Euler top](#a-freely-rotating-rigid-body) | 128 | [9.88828e-10, 9.88839e-10] | Yes |
| [Lorenz](#the-lorenz-system) | 128 | [1.27412e-9, 1.27413e-9] | No |
| [Duffing](#the-driven-duffing-oscillator) | 80 | [1.53917e-9, 1.53919e-9] | No |

For Duffing, the first failure is in **velocity at step 14**. The proof
also checks all four coordinates at every earlier sample. Lorenz first
fails in $y$ at step 112. Doubling the steps makes all three pass. The [full study](experiments/README.md)
gives the other grids, independent CAPD checks, and timings.

The proof works in two stages. First it fits a curve through consecutive
floating-point states. The difference between the curve's derivative and
the ODE gives a [bound along the entire curve](THEOREMS.md#polynomial-systems).
This step also proves that the initial value problem has a unique solution
on the interval.

For a tighter answer at the samples, we check a second curve through
higher-precision points on a finer grid. Suppose that curve is within
$r$ of the solution and its largest difference from RK4 on the common
grid is $d$. Then the largest RK4 sample error is between $d-r$ and $d+r$.
[AnTT checks both inequalities](analysis/src/TwoSided.antt). Neither curve
has to be the exact solution.

## The driven Duffing oscillator

A particle starts at the bottom of the left well and moves to the right.
Will it cross the barrier at $x=0$? The [experiment](lab/src/duffing.rt)
starts from $x(0)=-1$, $x'(0)=1$ and solves

$$
x''=x-x^3-\frac{1}{5} x'+\frac{3}{10}\cos(6t/5).
$$

The [proof](analysis/src/Driven.antt) shows that the particle crosses
**exactly once** on $[0,5/4]$, at a time in

$$
[1.126895385487,\;1.126895443281].
$$

RK4 also tracks the sine and cosine of the drive. With 80 steps the
largest difference from the finer grid is in the cosine. The proof
shows that **displacement alone** also misses the target of $10^{-9}$
at $t=5/4$.

## The Lorenz system

Start the [Lorenz system](lab/src/lorenz.rt) at $(1,1,1)$.

$$
x'=10(y-x),\qquad y'=28x-y-xz,\qquad z'=xy-\frac{8}{3} z.
$$

At $t=1/8$ the program returns $y=5.986813580002663$.
Its [sample function](lab/src/lorenz.rt) supplies a [proved radius](analysis/src/LabResults.antt)
of $2^{-25}$ for every coordinate at all 129 grid points. The
two-sided calculation above measures how conservative it is.

When does $y$ first reach 3? The [event proof](analysis/src/LorenzTrace.antt)
puts the unique crossing on this interval in

$$
[0.067151770671,\;0.067151770869].
$$

This is a short-time result. It says nothing about the long-term
predictability of a chaotic trajectory.

## A freely rotating rigid body

When does the angular velocity about the intermediate axis change sign?
The [Euler top example](lab/src/top.rt) solves three coupled equations in
scaled body coordinates, starting at $(3/5,-4/5,3/5)$.

$$
x'=-yz,\qquad y'=zx,\qquad z'=-xy.
$$

| Time | Computed *y* |
| ---: | ---: |
| 70/64 | -0.004862250983992851 |
| 71/64 | +0.010762295125258746 |

A [symmetry argument](THEOREMS.md#torque-free-rigid-body) bounds the
error at every sample by $2^{-27}$. That settles both signs. The
[general event proof](analysis/src/TopTrace.antt) locates the unique
reversal on $[0,2]$ much more precisely.

$$
1.098612287116 \le t_\ast \le 1.098612291502.
$$

Only afterwards do we use the analytic solution to
[cross-check that $t_\ast=\log 3$](analysis/src/EulerTop.antt).

## When a smaller step loses all motion

A particle moves at unit velocity for one second, starting at $2^{48}$.
RK4 in real arithmetic gives the exact displacement, 1, for any step size
that divides the interval. The [binary64 implementation](lab/src/main.rt)
behaves differently.

| Steps | Computed displacement |
| ---: | ---: |
| 16 | 1 |
| 32 | 0 |
| 32, measuring from the starting point | 1 |

At this position, $1/32$ is halfway to the next representable number.
The tie rounds back to the starting position at every step.
[The proof](analysis/src/Flight.antt) checks the stalled update, its
unit error after one second, and the result after shifting the origin.

## More examples

- Velocity Verlet keeps the [harmonic oscillator's energy](THEOREMS.md#oscillator-and-populations)
  within 0.01% of its initial value for over a million steps, even as the
  oscillator drifts out of phase.
- The [predator–prey example](analysis/src/PopulationInvariant.antt) uses
  RK4 to track two populations. Both stay positive at every time step.
- In the [backward Euler example](THEOREMS.md#backward-euler), the
  floating-point answer stops changing after seven Picard iterations.
  The residual in the implicit equation is still $2^{-56}$.

## Build and test

From the Rattle checkout, run `python3 rattle/examples/ode/tools/check.py --all` for the full
standalone suite. It also checks the Rattle syntax and confirms that
the proofs catch deliberately introduced errors.

To run the native examples, [build Rattle on x86-64 Linux](https://github.com/anthropics/rattle/blob/main/rattle/README.md#building-from-source).
Then run these commands from the directory containing `antt/`.

```sh
cd rattle
bazel test //examples/ode/...
bazel build //examples/ode/oracle:oracle //examples/ode/oracle/one:oneulp
bazel run //examples/ode/lab:lab
```

The [lab](lab/src/main.rt) runs the growth, decay, oscillator, Lorenz,
rigid body, Duffing, free motion and population examples. You can also run the smaller demos from `rattle/`.

```sh
bazel run //examples/ode/compare:compare  # Midpoint and RK4 at different step sizes
bazel run //examples/ode/growth:ode64     # Growth with one multiplication per step
bazel run //examples/ode:ode              # Motion with integer arithmetic
```
