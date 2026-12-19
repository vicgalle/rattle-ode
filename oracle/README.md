# Test the output of an ODE solver

Did a new build change the accuracy of your simulation? Save its output
as doubles. The checker gives you the first time and variable that miss
your target, or reports that every sample passes.

You can use a solver in any language. You need to specify a polynomial
initial value problem, the times you care about and the accuracy you
want. The checker does not need a formula for the solution.

## Try it

Follow the [AnTT setup](../README.md#try-the-proofs). Start in
`rattle/examples/ode` with Python 3.10 or later. This example uses SciPy
to produce the data. The compiler and reader use the standard library.

```sh
work=$(mktemp -d)
problem=oracle/examples/logistic.json
python3 -B oracle/ode_oracle.py build "$problem" "$work/logistic"
python3 -B oracle/solve_ivp.py "$problem" "$work/trace" --rtol 1e-4 --atol 1e-7
python3 -B oracle/ode_oracle.py check "$work/logistic" "$work/trace" --portable
```

On one run the first failure was halfway through.

```text
FAIL  step 16, t=1/2, y gave 0.35466124835052504, accepted range [0.354661240745831, 0.3546612480390558].
All 16 earlier scalar values pass.
```

Try tighter solver settings. We reuse the same proof and table.

```sh
python3 -B oracle/solve_ivp.py "$problem" "$work/trace" --rtol 1e-12 --atol 1e-15
python3 -B oracle/ode_oracle.py check "$work/logistic" "$work/trace" --portable
```

This time all 33 samples passed. Your solver version can change the
output. Its local error controls have a different job from the global
accuracy test here.

`--portable` selects an **unverified Python reader**. For the verified
Rattle scan, [build Rattle](../README.md#build-and-test) on x86-64 Linux,
run `bazel build //examples/ode/oracle:oracle` in the Rattle workspace
and omit `--portable`. Set `ODE_ORACLE` or use `--binary PATH` if you
put the executable elsewhere.

## Define a test

Here is the [logistic problem](examples/logistic.json).

```json
{
  "variables": ["y"],
  "initial": ["1/4"],
  "field": ["y*(1-y)"],
  "step": "1/32",
  "steps": 32,
  "atol": "1e-10",
  "rtol": "1e-8"
}
```

Every finite output $x$ for coordinate $i$ at sample $j$ must satisfy

$$
\lvert x-y_i(jh)\rvert \le a + r\lvert y_i(jh)\rvert .
$$

Here $a$ and $r$ are `atol` and `rtol`. The relative term uses the true
solution. The grid includes $j=0$ and $j=$ `steps`. Times are exact
rational multiples of `step`, even when your solver rounds them.

* List one equation per variable, in order. Use integer constants,
  addition, subtraction, products, nonnegative integer powers (`**`)
  and division by a nonzero constant. Add a state with derivative 1
  for explicit polynomial time dependence.
* Use integers or quoted rationals for initial values, step and
  tolerances. Quoted decimal strings give exact decimal values.
  The step must be positive. Tolerances are nonnegative. `rtol`
  defaults to zero.
* To test a subset of the state, set `"observe": ["x", "v"]` in the
  [Duffing problem](examples/duffing.json). Only supply those columns,
  in that order. The proof still handles the full system.
* Write one row per time, each row a sequence of little-endian IEEE
  binary64 numbers. Omit headers, times and padding. For NumPy arrays
  indexed by time then variable, use `values.astype("<f8").tofile(path)`.
  There is a [complete SciPy adapter](solve_ivp.py).

Other examples include [predator and prey](examples/predator.json),
[the Euler top](examples/top.json) and [Lorenz](examples/lorenz.json).

## Interpret a result

| Exit | Meaning |
| ---: | --- |
| 0 | All values pass. |
| 1 | The first failing value is finite and exceeds the target. |
| 2 | The first failing value is infinite or NaN. |
| 3 | The stream has the wrong size. |
| 4 | The Python command could not complete, for example because the proof was refused. |

Order is by time, then by column. A failure says nothing about a
solver's own advertised guarantees unless you have independently shown
they imply this target. A pass concerns the supplied bytes at the
requested times. It gives no accuracy guarantee between samples.

Sometimes the test itself asks too much. Build
[the precision example](examples/precision.json) with an absolute
tolerance of $5\cdot 10^{-17}$. At $t=5/256$ **no binary64 number**
is close enough to the true Duffing velocity. The proof identifies
this as the first impossible sample. There are 94 empty windows out of
1,284. No choice of integration method can make that output format pass.

## What the proof checks

1. Python proposes a polynomial for each step. AnTT checks its residual
   in the differential equation, a local Lipschitz bound and how much
   error can carry over from the previous step. The [continuation proof](theory/src/Segment.antt)
   constructs a real solution. [Uniqueness](theory/src/Compile.antt)
   holds in the [specified solution class](../analysis/src/Flow.antt).
2. The compiler proposes two 64-bit keys per scalar. AnTT checks both
   endpoints and the two values immediately outside. The
   [window theorem](theory/src/Window.antt) proves both directions for
   every binary64 input, including subnormals and both zeros.
3. The [Rattle function](src/main.rt) reads two byte slices. Its
   [contract](specs/Lib.antt) specifies the verdict and index. The
   [connection to the ODE](theory/src/Verdict.antt) uses that contract
   and the exact little-endian [serialization](theory/src/Encoding.antt)
   of the certified table. The application executable never runs an ODE solver.

The compiler can refuse to issue a table. If an endpoint is uncertain,
try `--order 16` or `--bits 192`. A smaller step may help if the
contraction test fails, but changes the requested grid. Exact ties can
remain unresolved. A refusal is different from a proof that a window is empty.

The generated `src/Lib.antt` records the actual mathematical problem.
Inspect it when using a new model. The JSON translation, the meaning
of an external solver's bytes, the Python commands and the native file
I/O are outside the proof. The verified scan assumes it receives exactly
the bytes of the certified table. The receipt only detects accidental
changes. To recheck someone else's table, inspect the model and run
`python3 -B oracle/ode_oracle.py audit DIRECTORY` in a trusted checkout
before use. Keep the installation unchanged while scanning.
See [verification assumptions](../VERIFICATION.md) for the kernel,
compiler and platform boundaries.

## Reproduce the study

The [study](study/README.md) includes actual solver outputs,
the first failing samples, comparisons against CAPD and instructions
for replaying the proofs. Run `python3 -B oracle/test.py` for a smaller
test that also asks the kernel to reject deliberately damaged bounds.
