# ODE solvers for Rattle

This library solves ordinary differential equations of the form `y′ = f(y)`
in [Rattle](https://github.com/anthropics/rattle/tree/main/rattle).
We use [AnTT](https://github.com/anthropics/rattle/tree/main/antt) to
prove the order of each method. For several examples, we also prove how
close the floating-point result is to the exact solution.

## Set up the library

Clone this repository into `rattle/examples/ode` inside a Rattle checkout.
The proof files use relative paths to find AnTT and Rattle's arithmetic
libraries. These commands use the Rattle revision we tested.

```sh
git clone https://github.com/anthropics/rattle.git
cd rattle
git checkout 3237c1496bb7566637d2bacf51c67d8c984d4e56
git clone https://github.com/vicgalle/rattle-ode.git rattle/examples/ode
```

## Start with exponential growth

Take `y′ = y` with `y(0) = 1`. We know the solution is `y(t) = exp(t)`,
so at `t = 1` the answer should be *e* ≈ 2.718281828459045.

You can try this with AnTT alone. Stay in the Rattle checkout, in the
directory containing `antt/`. Skip the first command if you've already built AnTT.

```sh
(cd antt && cargo build --release -p antt)
python3 rattle/examples/ode/tools/check.py --examples
```

The `Growth` line shows how close three methods get to *e*.

| Method | Steps | Value at t = 1 | Absolute error bound |
| --- | ---: | ---: | ---: |
| Midpoint | 256 | 2.7182749357407454 | 2⁻¹⁶ |
| Classical RK4 | 256 | 2.718281828453785 | 2⁻³⁶ |
| Dormand–Prince 5 | 128 | 2.7182818284590637 | 2⁻⁴¹ |

The [bounds in the last column](analysis/src/RoundedRun.antt) hold
**at every step**. For example, the RK4 result stays within 2⁻³⁶
(about 1.5 × 10⁻¹¹) of `exp(t)` all the way to `t = 1`. The proof
accounts for rounding in each 64-bit floating-point operation.

AnTT has checked these bounds for the solver models. Verification of
the Rattle code against its contracts is still pending.

## The same calculation in Rattle

Add `"//examples/ode:steppers"` and `"//examples/ode/fp:odefloat"` to
your [Bazel target's dependencies](lab/BUILD.bazel). The first provides
the solvers. The second handles 64-bit floating-point arithmetic.

`Growth` supplies the derivative `f(y) = y`. We start at 1 and take
256 steps of size 1/256.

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

For your own scalar equation, implement [`Field`](fp/src/lib.rt).
The `eval` method computes the derivative. The ghost function `rhs`
describes that calculation to AnTT. The [`Reaction` example](lab/src/main.rt)
shows both for `y′ = −y²`.

## Adaptive steps

The [adaptive solver](src/lib.rt) computes two estimates for each step.
If they differ by more than the tolerance, it tries a shorter step.
Set `fifth` to `true` for Dormand–Prince 5(4) or `false` for midpoint/Euler 2(1).

The [growth example](lab/src/main.rt) divides the interval from 0 to 1
into 1,024 ticks. The solver first tries to cover all 1,024 in one step.

The solver returns `(elapsed, value)`. If even a single tick fails the
tolerance test, it stops at the last accepted state. Check that
`elapsed == 1024` before using `value` as the answer at time 1.

Two estimates can agree and still be wrong. In [one example](analysis/src/BlindSpot.antt),
the derivative is zero at every time the solvers sample. Both methods
accept the step at zero tolerance. They return 0 when the exact answer is 17.

## More examples

- Velocity Verlet keeps the [harmonic oscillator's energy](THEOREMS.md#oscillator-and-populations)
  within 0.01% of its initial value for over a million steps, even as the
  oscillator drifts out of phase.
- The [predator–prey example](analysis/src/PopulationInvariant.antt) uses
  RK4 to track two populations. Both stay positive at every time step.
- In the [backward Euler example](THEOREMS.md#backward-euler), the
  floating-point answer stops changing after seven Picard iterations.
  The proof gives the exact remaining error.

The [theorem guide](THEOREMS.md) gives the assumptions for each result
and explains how to [bound roundoff for a new equation](THEOREMS.md#using-the-binary64-proof-library).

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

The [lab](lab/src/main.rt) runs the growth, decay, oscillator and
population examples. You can also run the smaller demos from `rattle/`.

```sh
bazel run //examples/ode/compare:compare  # Midpoint and RK4 at different step sizes
bazel run //examples/ode/growth:ode64     # Growth with one multiplication per step
bazel run //examples/ode:ode              # Motion with integer arithmetic
```
