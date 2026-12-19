# ODE solvers for Rattle

Solve $y' = f(y)$ in [Rattle](https://github.com/anthropics/rattle/tree/main/rattle)
and use [AnTT](https://github.com/anthropics/rattle/tree/main/antt) to
prove how far the computed answer can be from the true solution.

[Certified solutions](#certified-solutions) · [Compare the solvers](#compare-the-solvers) · [Lorenz system](#the-lorenz-system) · [Rigid body example](#a-freely-rotating-rigid-body) · [Try the proofs](#try-the-proofs) · [Use your own equation](#use-your-own-equation) · [Theorem guide](THEOREMS.md)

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
also checks the Rattle implementations against their contracts. Both use
the same [grid definitions](fp/specs/Lib.antt).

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

## Adaptive steps

[`Adaptive`](fp/src/lib.rt#L94) compares two estimates of the next value.
Set `fifth` to `true` for Dormand–Prince 5(4) or `false` for midpoint/Euler
2(1). If the estimates differ by more than the tolerance, the solver tries
a shorter step.

[`adaptive`](src/lib.rt#L155) returns `(elapsed, value)`. If even one tick
fails the test, it stops at the last accepted state. **Check `elapsed`**
before using `value` as the answer at the requested time.

For [exponential growth](lab/src/main.rt#L84), a tick lasts $1/1024$ time
units. The [binary64 proof](analysis/src/AdaptiveGrowth.antt#L146) covers
any initial step size and any target through tick 1,024. Both solvers reach
the target. Midpoint/Euler at tolerance $2^{-16}$ has absolute error at most
$2^{-15}$, and Dormand–Prince at tolerance $2^{-32}$ has error at most $2^{-30}$.

Why does the equation matter? In [a counterexample](analysis/src/BlindSpot.antt),
the derivative vanishes at every sampled time. Both adaptive solvers accept
a step at zero tolerance and return 0. The exact answer is 17.

## The Lorenz system

How do you check a numerical answer when you have no formula for the
solution? Start the [Lorenz system](lab/src/lorenz.rt) at $(1,1,1)$.

$$
x'=10(y-x),\qquad y'=28x-y-xz,\qquad z'=xy-\frac{8}{3}z.
$$

After 128 RK4 steps of size $1/1024$, the [example](#try-the-proofs)
prints the values below. The last column gives [proved intervals](analysis/src/Lorenz.antt#L234)
for the true solution at $t=1/8$.

| Coordinate | Computed value | Proved interval |
| --- | ---: | --- |
| x | 2.8174527092036707 | [2.81742, 2.81749] |
| y | 5.986813580002663 | [5.98678, 5.98685] |
| z | 1.3539728294135567 | [1.35394, 1.35401] |

The proof fits a cubic curve through each pair of rounded samples. It
then asks how closely the curve's slope follows the differential equation.
That mismatch, called the **residual**, tells us how much error the curve
can accumulate.

The [absolute error bound](analysis/src/Lorenz.antt#L215) is $2^{-15}$
per coordinate at all 129 samples, including roundoff. It also holds
[between samples](analysis/src/Lorenz.antt#L210) for the cubic curve.
The certificate ends at $t=1/8$.

AnTT proves this for any solution with the stated initial values and checks
uniqueness. The [existence argument](THEOREMS.md#the-lorenz-system)
uses a standard theorem outside AnTT.

## A freely rotating rigid body

A rigid body spins freely in space. When does its angular velocity about
the intermediate axis change sign? The [Euler top example](lab/src/top.rt)
uses RK4 to solve three coupled nonlinear equations in scaled body coordinates.

$$
x'=-yz,\qquad y'=zx,\qquad z'=-xy.
$$

For the initial state $(3/5,-4/5,3/5)$, the `Euler top` line from
[the examples](#try-the-proofs) shows two consecutive samples.

| Time | Computed *y* |
| ---: | ---: |
| 70/64 | -0.004862250983992851 |
| 71/64 | +0.010762295125258746 |

The [residual check](THEOREMS.md#torque-free-rigid-body) fits a quintic
curve through each pair of rounded samples. Each coordinate stays within
$2^{-27}$ of the true solution at all 129 grid points and along the
curve between them. The bound includes roundoff.

Both signs are reliable, but the samples are $1/64$ of a time unit apart.
How precisely can we locate the reversal without taking another step?

The equations give $x=z$ and $x^2+y^2=1$ along this trajectory. So
$y'=1-y^2$, which is very close to 1 near the crossing. Starting from the
last negative sample, the [proof](analysis/src/TopEvent.antt#L130)
shows there is exactly one reversal on $[0,2]$ and puts it in the interval

$$
1.09861228 \le t_\ast \le 1.09861230.
$$

The certificate uses the computed samples and the equations alone.
As a [cross-check](analysis/src/EulerTop.antt#L108), the closed-form
solution gives $t_\ast=\log 3$, inside the proved interval.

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
bazel run //examples/ode/lab:lab
```

The [lab](lab/src/main.rt) runs the growth, decay, oscillator, Lorenz,
rigid body and population examples. You can also run the smaller demos from `rattle/`.

```sh
bazel run //examples/ode/compare:compare  # Midpoint and RK4 at different step sizes
bazel run //examples/ode/growth:ode64     # Growth with one multiplication per step
bazel run //examples/ode:ode              # Motion with integer arithmetic
```
