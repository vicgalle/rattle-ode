# When does the reference change the result?

We tested 201 binary64 trajectories on three grids. For each one we
asked whether **every** reported value was within an absolute tolerance
of the solution. We used three targets per trajectory. The 603 decisions
include the initial value and all state variables.

| Absolute target | Pass | Fail | Unresolved with CAPD double | False passes with rounded reference |
| --- | ---: | ---: | ---: | ---: |
| $10^{-9}$ | 144 | 57 | 0 | 0 |
| $10^{-13}$ | 76 | 125 | 0 | 0 |
| Half the largest binary64 spacing on the grid | 40 | 161 | 72 | 2 |

The high-precision CAPD intervals reproduced **all 13,086 pairs of
cutoffs** in these nine tables. Keeping that extra precision matters.
Rounding the reference to binary64 first changed two pass/fail answers
in the last row and moved the first failure for 14 other traces.
At the two looser targets, the rounded reference gave the same decisions
and locations as the proof.

## A velocity that looks close enough

We repeated the last test for the 67 Duffing runs with just position
and velocity. This is a separate projection of existing data, added
after looking at the full state. The target was $2^{-53}$. Eighteen
runs passed. Four more would have passed against a rounded reference.

For example, the `heyoka-f64-18-std` output at $t=101/256$ was
`0.9364431885546205`. The nearest double to the true velocity is
`0.9364431885546204`. Their difference is exactly $2^{-53}$. The error
against the true solution is about $1.03045$ times the budget.
The [full results](results/decisions.csv) give zero-based scalar
indices in time-major order. Empty fields mean no such index. The
`physical` rows use the two-column indexing of the separate run.
[The summary](results/summary.json) includes bounds on the error ratios.

These targets are external tests of global sample accuracy. A failure
does not by itself indicate a bug in an integrator or its step control.

## Inputs and comparison rules

* The [Euler top](../examples/top.json), [Lorenz system](../examples/lorenz.json)
  and [Duffing oscillator](../examples/duffing.json) use exact rational
  coefficients. The output times are exactly representable. The
  largest spacings give half-spacing targets of $2^{-54}$, $2^{-51}$
  and $2^{-53}$ respectively. Every scalar admits at least one passing
  binary64 value at each of these targets. This choice tests fine
  distinctions without making success impossible.
* Each grid has 36 SciPy outputs, 30 heyoka outputs and one [recorded
  Rattle RK4 run](../../experiments/README.md). [The collector](collect.py)
  varies six SciPy methods and six pairs of local tolerances. It varies
  working precision, requested tolerance and high-accuracy mode in
  heyoka. All outputs are stored as binary64. The settings are a sweep,
  not a statistical sample. Some outputs coincide bit for bit.
* For an interval $[l,u]$ and submitted $x$, a pass requires
  $[l,u]\subseteq[x-a,x+a]$. A disjoint interval proves failure. All
  other cases are unknown. Any proven failure refutes the trajectory,
  even with earlier unknowns. At $10^{-13}$, for instance, CAPD double
  settles every whole trajectory, but leaves seven first failure
  locations unresolved.
* We used [double intervals](../../experiments/results/grids.json.gz)
  from CAPD order 20 and [multiprecision intervals](mp.cpp) from CAPD
  order 36 with 160-bit MPFR and target $10^{-40}$. We kept the two MPFR
  endpoints as exact dyadic rationals. For every coordinate both
  endpoints round to the same binary64 number. We tested that rounded
  number using exact subtraction, isolating the effect of rounding the
  reference. These comparisons assume CAPD enclosed the intended solution.
  No CAPD result enters an AnTT proof.
* For a common numerical baseline we also compared to SciPy DOP853
  at `rtol=1e-13` and `atol=1e-16`. At the $10^{-13}$ global target
  this rejects all 76 passing traces. The three self-comparisons
  accept the reference runs, all of which actually fail that target.

## Costs

On an Intel Xeon Silver 4214, for the nine full-state tables, proposing
one table took 3.09–4.35 seconds. Checking it from source took
14.64–16.37 seconds. Each number is the median of three runs.
A table occupies 16 bytes per scalar, or 20,544–24,624 bytes.
Scanning a passing buffer of 1,284–1,539 values took 2.24–2.72 microseconds
per call. These are medians of nine batches over the same in-memory
inputs. They exclude loading files, starting a process and compiling Rattle.

For comparison, CAPD-MP computed and sampled the corresponding
enclosures in 0.28–0.39 seconds per grid. It needs one integration
per grid for all the tolerances. It is an effective way to obtain tight
reference values. The additional work here produces a proof for every
possible future input and checks the implementation of the byte scan.

## Reproduce

From `rattle/examples/ode` with Python 3.10 or later, the first command
only needs the standard library. The second requires [both AnTT kernels
on Linux](../../VERIFICATION.md#rechecking-the-mathematics).

```sh
python3 -B oracle/study/verify.py
python3 -B oracle/study/recheck.py --compare oracle/study/results/statements.json
```

The first reconstructs the inputs, reference comparisons and summary.
It checks digests of the generated proofs and tables and compares
the archived native verdicts with the portable reader. The second
regenerates and checks the formal statements. Neither reproduces elapsed
time. [Raw measurements](results/timings.json) give the sample timings
and executable digests.

To collect new traces, install the versions in [the index](results/traces.json)
in an isolated Python environment. We used Python 3.14.6 on x86-64 Linux
and one logical CPU. Set `cpu` to an available CPU on your host.
For an exact replay of our inputs, copy the existing `traces.*` instead
of running `collect.py`. New library builds may change the output bits.

```sh
work=$(mktemp -d)
cpu=18
out="$work/results"
mkdir -p "$out"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c "$cpu" python3 -B oracle/study/collect.py "$out"
```

To regenerate the reference data and timings, install the MPFR and GMP
development headers. We used the [same CAPD revision and toolchain](../../experiments/README.md#repeat-the-timings)
with multiprecision enabled, MPFR 4.2.2 and GMP 6.3.0. Build the
[Rattle executable](../README.md#try-it) first.

```sh
git clone --branch v6.0.0 --depth 1 https://github.com/CAPDGroup/CAPD.git "$work/capd"
cmake -S "$work/capd" -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DCAPD_ENABLE_MULTIPRECISION=true
cmake --build "$work/build" -j 4
config="$work/build/bin/capd-config"
g++ $("$config" --cflags) oracle/study/mp.cpp $("$config" --libs) -lmpfr -lgmp -o "$work/multi"
binary=../../bazel-bin/examples/ode/oracle/oracle
taskset -c "$cpu" python3 -B oracle/study/run.py --binary "$binary" --mp "$work/multi" --out "$out" --traces "$out"
python3 -B oracle/study/verify.py --out "$out" --write
```

The study uses the archived Rattle words and CAPD double intervals
from the [earlier experiment](../../experiments/README.md).
The Rattle scan runs once per submitted trace for correctness. The
timing loop uses a passing high-precision trace and a low-accuracy RK45
trace to measure early exit separately.
