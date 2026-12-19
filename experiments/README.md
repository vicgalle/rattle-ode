# Can we trust all the samples?

We ran the same binary64 RK4 implementation on 15 grids. We asked
whether **every coordinate at every grid point** was within $10^{-9}$
of the solution. A direct continuous error bound settled four cases.
A second checked trajectory settled all fifteen. Seven pass. For the
other eight, we prove which sample first violates the tolerance.

The [proof guide](../THEOREMS.md#polynomial-systems) explains the
mathematics. The [verification guide](../VERIFICATION.md) separates
the numerical theorem, program contracts and native measurements.

## Accuracy

Let $E$ be the maximum absolute error over the stated grid, including
the initial point. For Duffing this includes both forcing coordinates.
The step is $h=2^{-k}$. We stop the Euler top at 2, Lorenz at $1/8$
and Duffing at $5/4$.

* **Estimate** uses an 85-digit Taylor calculation. It is a numerical
  cross-check.
* **Direct** bounds both the samples and the continuous quintic through
  the RK4 samples. **Ratio** divides that bound by the estimate.
* **Proved interval** encloses $E$ by checking a more accurate guide
  against the same ODE, then comparing it with RK4. Bounds in this table
  are rounded outwards.
* **Last step** is the last index covered by the direct radius at a
  separate tolerance of $10^{-6}$. This run can go past the original
  endpoint. Its proof checks the first over-budget step and rules out
  any longer accepted prefix below the same tolerance.

| System | k | Steps | Estimate | Direct | Ratio | Proved interval for E | Meets 1e-9 | Last step |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- | ---: |
| Euler top | 4 | 32 | 2.5947e-7 | 8.5774e-6 | 33.1 | [2.59466e-7, 2.59467e-7] | No | 16 |
| Euler top | 5 | 64 | 1.5963e-8 | 3.1508e-7 | 19.7 | [1.59629e-8, 1.59630e-8] | No | 89 |
| Euler top | 6 | 128 | 9.8883e-10 | 1.4220e-8 | 14.4 | [9.88828e-10, 9.88839e-10] | Yes | 353 |
| Euler top | 7 | 256 | 6.1512e-11 | 7.3935e-10 | 12.0 | [6.15074e-11, 6.15168e-11] | Yes | 1077 |
| Euler top | 8 | 512 | 3.8354e-12 | 4.1966e-11 | 10.9 | [3.83076e-12, 3.84001e-12] | Yes | 2878 |
| Lorenz | 8 | 32 | 3.2015e-7 | 9.3681e-6 | 29.3 | [3.20153e-7, 3.20154e-7] | No | 15 |
| Lorenz | 9 | 64 | 2.0258e-8 | 4.6746e-7 | 23.1 | [2.02581e-8, 2.02582e-8] | No | 75 |
| Lorenz | 10 | 128 | 1.2741e-9 | 2.6202e-8 | 20.6 | [1.27412e-9, 1.27413e-9] | No | 226 |
| Lorenz | 11 | 256 | 7.9888e-11 | 1.5522e-9 | 19.4 | [7.98873e-11, 7.98883e-11] | Yes | 565 |
| Lorenz | 12 | 512 | 5.0144e-12 | 9.4475e-11 | 18.8 | [5.01391e-12, 5.01481e-12] | Yes | 1295 |
| Duffing | 4 | 20 | 3.9198e-7 | 2.1491e-5 | 54.8 | [3.91977e-7, 3.91978e-7] | No | 2 |
| Duffing | 5 | 40 | 2.4590e-8 | 6.2726e-7 | 25.5 | [2.45902e-8, 2.45904e-8] | No | 48 |
| Duffing | 6 | 80 | 1.5392e-9 | 2.6226e-8 | 17.0 | [1.53917e-9, 1.53919e-9] | No | 160 |
| Duffing | 7 | 160 | 9.6261e-11 | 1.3217e-9 | 13.7 | [9.62538e-11, 9.62687e-11] | Yes | 386 |
| Duffing | 8 | 320 | 6.0181e-12 | 7.3777e-11 | 12.3 | [6.01069e-12, 6.02557e-12] | Yes | 886 |

The coarsest **tested** passing grids have 128, 256 and 160 steps,
respectively. These results do not assert that every finer grid must
pass. For the 12 adjacent pairs the [comparison theorem](../analysis/src/Maximum.antt)
proves $15.8\,E_{h/2}\le E_h\le16.26\,E_{h/2}$. These endpoints summarize
the observed range and were chosen after inspecting the intervals.
[Free flight](../analysis/src/Flight.antt) shows how a half step can
also lose every increment when rounding dominates.

### Where does each failure start?

Each row gives the **first** sample outside the tolerance. The fourth
column bounds every error in every earlier sample, starting at step 0.
The last column is a lower bound for the named coordinate at the
failing step. Both columns round outwards.

| System | Steps | First failure | Earlier errors at most | Failing error at least |
| --- | ---: | --- | ---: | ---: |
| Euler top | 32 | $y_1$ | 4.665e-15 | 2.5349e-9 |
| Euler top | 64 | $y_{21}$ | 8.821e-10 | 1.2314e-9 |
| Lorenz | 32 | $y_1$ | 4.478e-16 | 2.0630e-8 |
| Lorenz | 64 | $y_2$ | 6.486e-10 | 1.2504e-9 |
| Lorenz | 128 | $y_{112}$ | 9.974e-10 | 1.0113e-9 |
| Duffing | 20 | $v_1$ | 7.437e-15 | 1.1141e-7 |
| Duffing | 40 | $v_1$ | 7.437e-15 | 3.6719e-9 |
| Duffing | 80 | $v_{14}$ | 9.827e-10 | 1.0188e-9 |

For Duffing at 80 steps, the biggest difference from the guide occurs
in the cosine. The displacement at $t=5/4$ independently misses the
target, with a certified error greater than $1.35404\cdot10^{-9}$.
The Euler top illustrates a different pitfall. Its endpoint error on
the 128-step grid is about $6.66\cdot10^{-10}$. The largest discrepancy
from the guide occurs earlier, at step 97.

### How tight are the intervals?

The guide is an untrusted list of dyadics, proposed by an order-24 Taylor
method at 50 decimal digits and truncated toward zero on a $2^{-80}$
mesh. We apply the same rational residual test as for RK4. Each guide
is shared by all five grids of one problem. If its radius is $s$ and
the largest grid difference is $d$, the error lies between $d-s$ and
$d+s$. The largest relative half-width $s/d$ is below 0.124%.

| Guide | Steps | Radius, rounded up | Time to propose | Time to check |
| --- | ---: | ---: | ---: | ---: |
| Euler top | 2,048 | 4.621e-15 | 10.71 s | 41.41 s |
| Lorenz | 2,048 | 4.478e-16 | 10.76 s | 45.72 s |
| Duffing | 1,280 | 7.437e-15 | 8.27 s | 36.95 s |

Each check above covers the guide, event, five error comparisons and
tolerance decisions, first failures and four refinement ratios.
Times are medians of three runs.
The separate replay also checks the actual word lists against the model.

### Events in continuous time

The derivative of the selected coordinate is at least $1/4$ over each
whole integration interval. Each event therefore occurs exactly once.
The finer guides give these rational brackets for its time.

| Event | Guide lower endpoint | Guide upper endpoint | Guide width | CAPD width |
| --- | ---: | ---: | ---: | ---: |
| Euler top, y = 0 | 1.098612288668108887 | 1.098612288668110496 | 1.609e-15 | 5.33e-15 |
| Lorenz, y = 3 | 0.067151770754218939 | 0.067151770754218943 | 4e-18 | 1.94e-16 |
| Duffing, x = 0 | 1.126895412831107334 | 1.126895412831123395 | 1.6061e-14 | 5.11e-15 |

The [lab](../lab/src/main.rt) returns coarser fractions with denominator
$10^{12}$ from the direct RK4 proof. The 15 direct timing runs use
$10^{14}$. The guide uses $10^{18}$. Each enclosure uses the radius
at the end of the last cell needed for the signs. The decimal mesh
only sets the resolution at which we search for endpoints.

## Independent comparison

[CAPD::DynSys](https://doi.org/10.1016/j.cnsns.2020.105578) integrates
the same **real** initial value problems. We use interval division for
nonintegral parameters and initial data. The [driver](capd.cpp) uses
`IOdeSolver` of order 20 and `C0Rect2Set` with adaptive internal steps.
It evaluates the dense solution on the exact output grid and uses a
separate [Poincaré map](https://doi.org/10.1016/j.cnsns.2022.106366)
integration for the first upward crossing.

For a recorded word decoded as $y$ and a CAPD interval $[a,b]$,
the error lies between $\max(0,a-y,y-b)$ and $\max(y-a,b-y)$.
Maximizing each endpoint separately bounds the **same grid error**
as the formal study. This comparison agrees on all 15 tolerance
decisions. CAPD gives narrower error intervals on the top and Duffing.
The checked guide is narrower on Lorenz. This depends on the chosen
precision, integrator and problem.

The [numerical reference](reference.py) uses a separate Taylor
integration at order 42 with 85 decimal digits on a mesh twice as fine
as the finest RK4 grid. The same code also generates the lower-precision
guide guesses. The reference differs from an order-30, 60-digit rerun
by less than $1.2\cdot10^{-58}$ across the compared samples and event
times. For the top, we additionally compare with the closed form.
CAPD encloses all reference samples and crossing times. The AnTT
proofs need none of these numerical agreements.

## Costs

The three tasks have different outputs. **RK4** returns one terminal
state. **CAPD grid** includes validated integration and evaluation at
all grid points. **CAPD event** runs a second integration. **Check**
is a fresh AnTT process checking the direct trajectory and event with
state checkpoints. It includes the imported proofs. **Module** reports
just the elaboration and kernel counters for the generated module.
Proposal time is separate.

| System | Steps | RK4 (µs) | CAPD grid (ms) | CAPD event (ms) | Proposal (ms) | Check (s) | Module (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Euler top | 32 | 0.953 | 1.170 | 0.827 | 176.6 | 8.00 | 0.57 |
| Euler top | 64 | 1.870 | 1.250 | 0.787 | 190.2 | 8.96 | 1.17 |
| Euler top | 128 | 3.843 | 1.453 | 0.802 | 390.2 | 10.11 | 2.30 |
| Euler top | 256 | 7.646 | 1.764 | 0.804 | 776.6 | 12.46 | 4.63 |
| Euler top | 512 | 15.444 | 2.597 | 0.797 | 1552.3 | 17.15 | 9.27 |
| Lorenz | 32 | 1.060 | 0.466 | 0.465 | 104.6 | 8.62 | 0.74 |
| Lorenz | 64 | 2.126 | 0.635 | 0.514 | 205.8 | 9.34 | 1.48 |
| Lorenz | 128 | 4.521 | 0.740 | 0.462 | 397.1 | 10.15 | 2.76 |
| Lorenz | 256 | 8.802 | 1.125 | 0.466 | 757.8 | 12.94 | 5.51 |
| Lorenz | 512 | 17.143 | 1.860 | 0.468 | 1527.2 | 18.41 | 11.00 |
| Duffing | 20 | 0.706 | 0.798 | 0.960 | 80.9 | 7.92 | 0.57 |
| Duffing | 40 | 1.462 | 0.887 | 0.941 | 153.3 | 8.56 | 1.17 |
| Duffing | 80 | 2.862 | 1.116 | 0.997 | 301.4 | 9.64 | 2.30 |
| Duffing | 160 | 5.807 | 1.473 | 0.999 | 596.3 | 12.04 | 4.66 |
| Duffing | 320 | 11.531 | 2.081 | 0.904 | 1160.8 | 16.94 | 9.45 |

Times are medians. Each native batch does about one million RK4 steps,
split into repeated runs of the given length. The driver uses
`black_box` and excludes printing and sample collection. The CAPD times
include solver and set construction, excluding field parsing and I/O.
We took nine measurements after warm-up for each native task and three
for each direct proof and proposal. [The CSV](results/summary.csv)
includes each proof's wall-time range. Raw timings are in the JSON files.

The [state checkpoints](../analysis/src/Checkpoints.antt) include the
computed state and radius every 16 steps, with additional cuts for
events or stopping indices. AnTT verifies both against the preceding
block. The earlier version saved only the radius, so each block
recomputed the state from the beginning. On the 512-step Lorenz grid
the median wall time went from 37.92 to 18.41 seconds. On the longest
stopping test, 2,878 accepted steps of the Euler top and one over budget,
the corresponding medians were 459.05 and 56.84 seconds. Each
stopping test ran three times.
Short grids sometimes show no gain.

The host was a shared x86-64 Linux machine with an Intel Xeon Silver
4214 at 2.20 GHz and kernel 7.0.0-44-generic. We pinned native runs
to logical CPU 18, direct proofs to 10 and guide checks to 16. The
two direct proof variants ran in separate batches. These times describe
one configuration. They include no compiler build or dual-kernel replay.

## Reproduce the results

Use the [pinned Rattle checkout](../README.md#try-the-proofs) and run the
following commands from `rattle/examples/ode`. Python 3.10 or later is
needed. The scripts use only the standard library. The recorded run
used Python 3.14.6.

### Inspect the recorded experiment

```sh
python3 -B experiments/verify.py
```

This needs only Python. It reads [the measured words and CAPD intervals](results/grids.json.gz),
recomputes the numerical references and proposed certificates, matches
the generated sources to the recorded digests and checks the summary.
It cannot validate a proof or reproduce a wall-clock measurement.

### Replay the proofs

Build `antt` and `antt-core` on Linux as described in the
[verification guide](../VERIFICATION.md). To inspect all the generated
proofs, choose a new directory outside the library.

```sh
work=$(mktemp -d)
python3 -B experiments/recheck.py --emit "$work/trial"
python3 -B experiments/recheck.py --study -j 4 --compare experiments/results/statements.json
python3 -B experiments/negative.py
```

The replay regenerates 78 modules. There are 15 direct grids and
15 stopping tests in each of two checkpoint modes, three guide modules
and 15 recordings. Both AnTT kernels checked 366 modules including dependencies.
`antt-core` reported no axioms for the 225 selected statements.
For example, `AccuracyDuffing.exceeds6` proves failure on the 80-step
grid. `NativeDuffing6.observed` gives the two-sided bounds for the
decoded words from Linux. `NativeDuffing6.decision` proves that velocity
at step 14 violates the tolerance and all earlier samples pass.
The negative tests change the sign of a recorded zero, shrink an
alleged maximum by $2^{-80}$, move the first Lorenz failure one step
later and demand an unjustified refinement factor.

### Repeat the timings

Build [the native lab](../README.md#build-and-test) first.
Our CAPD revision is `693998cd6d73a0c4e1b141bfb79fcad1c40c3cbe`.
We used CMake 3.26.3, GCC 15.2.0 and CAPD's FILIB configuration with
SSE and `-frounding-math`. Keep the flags from `capd-config`.

```sh
work=$(mktemp -d)
git clone --branch v6.0.0 --depth 1 https://github.com/CAPDGroup/CAPD.git "$work/capd"
cmake -S "$work/capd" -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DCAPD_ENABLE_MULTIPRECISION=false
cmake --build "$work/build" -j 4
config="$work/build/bin/capd-config"
g++ $("$config" --cflags) experiments/capd.cpp $("$config" --libs) -o "$work/validated"
lab=../../bazel-bin/examples/ode/lab/lab
out="$work/results"
python3 -B experiments/measure.py --lab "$lab" --capd "$work/validated" --out "$out"
python3 -B experiments/proofs.py --out "$out/proofs.json"
python3 -B experiments/proofs.py --states --out "$out/checkpoints.json"
python3 -B experiments/accuracy.py --out "$out/accuracy.json"
python3 -B experiments/verify.py --out "$out" --write
```

For CPU affinity, prefix each Python command with `taskset -c CPU`,
choosing an available logical CPU. The proof timings use `antt report
--no-cache` with a 500-million-step limit per checking task. A run
interrupted between completed cases can resume with `--resume` on
`proofs.py`. [`proofs.json`](results/proofs.json) and
[`checkpoints.json`](results/checkpoints.json) contain the two sets of
direct results. [`accuracy.json`](results/accuracy.json) contains the guide
data. [`measurements.json`](results/measurements.json) records the binary
digests, host, numerical checks and raw native times.
