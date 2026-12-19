# Can rounding a reference change a solver test?

It can change the verdict in either direction, even when **every
reference value is a nearest double**. We found two useful regression
tests in actual solver outputs.

| System | Error measured against a nearest double | Error against the solution, in ULP | Example budget | Mistake |
| --- | ---: | ---: | ---: | --- |
| [Van der Pol](problems.py) | 256 | $(256.3043212890625, 256.304443359375]$ | 256 | False pass |
| [Brusselator](problems.py) | 2 | $(1.920166015625, 1.9202880859375]$ | 1.953125 | False failure |

Both files are `heyoka-f64-14-std` runs. The budget in the last
example illustrates a point inside the disagreement interval. With
integer ticks, use 16,000 ticks (1.953125 ULP). An ULP here is the
binary64 spacing at the **exact** coordinate, held fixed in both tests.
Both subtractions are exact. Rounding the reference is the only change.

[Run the first example](../README.md#try-it) or replace `vdp` with
`brusselator`. The [optional proof for a run](../README.md#publish-a-checkable-result)
establishes both scores and every budget on which the tests disagree.

## How often did we see a difference?

We collected 795 runs on [12 grids](problems.py). Several runs produced
identical bytes. Counting each file once per problem leaves 624 files.

| Local budget | Files passing | False passes against the rounded reference | False failures |
| --- | ---: | ---: | ---: |
| 1/4 ULP | 0 | 12 | 0 |
| 1/2 ULP | 12 | 0 | 0 |
| 1 ULP | 43 | 15 | 0 |
| 2 ULP | 74 | 9 | 0 |
| 4 ULP | 90 | 0 | 0 |
| 256 ULP | 130 | 3 | 0 |

At 1/4 ULP the target is impossible on every grid. At 1 ULP the
15 false passes came from seven problems and correspond to 24 runs.
At an absolute tolerance of $10^{-9}$ all 795 decisions and first
failure locations agree with the rounded-reference test. Of these
runs, 597 passed. These counts describe the files in the experiment.
The method and tolerance settings are correlated. There is no estimate
of how frequently a solver makes a mistake.

The table only shows selected budgets. [The full sweep](results/ulp_sweep.csv)
includes all runs and distinct files. In particular, the absence of
false failures at these powers of two does not extend to intermediate
budgets.

### What happened at one ULP?

Of the 624 distinct files, 12 came in below one ULP against the
rounded reference and 566 came in above it. Those 578 verdicts
were correct. The 46 files **exactly on the boundary** split into
31 genuine passes and 15 failures. Among files rejected by both
tests, rounding delayed the first failure in 137 cases.
[Try the Brusselator](../README.md#find-the-first-error-over-one-ulp)
or see the [per-grid counts](results/one_ulp.csv) and
[first failure in every run](results/one_ulp_runs.csv). Indices
start at zero. The number of entries marks a passing file.

The direction has a [proof](../theory/src/HalfUlp.antt). Each reference
value on these grids lies strictly within half a local spacing of the
solution. Under that condition, at any supported multiple of half
an ULP, only a rounded-reference error equal to the budget can
change the verdict. The reference can accept a bad file. It cannot
reject a good one. This holds for future submissions too, provided
both tests use the spacing at the true sample. The 1.953125 ULP
example above uses a budget between such multiples.

### Which settings would you pick?

All 15 false passes at one ULP came from heyoka. The same 15 files
arose from 24 runs across seven problems. Every genuine pass was
also from heyoka. This is a question about testing near the accuracy
limit of the output format. We are not ranking solvers.

For each problem, precision and high-accuracy setting we tried
heyoka tolerances $10^{-j}$ for $j=10,14,18,24,32$. In an exploratory
analysis we picked the loosest tested tolerance that passed at one ULP.
The [choice](results/settings.csv) changed in 18 of the 72 sweeps
when we used nearest doubles. In 15 a tighter setting did pass.
In three none passed. On Lorenz in binary64, for example, the
rounded test selected $10^{-14}$ in both accuracy modes. The first
passing setting was $10^{-32}$ in both. The settings are correlated
and errors need not decrease monotonically with the tolerance.

Would one or two extra fraction bits in the reference work? We
retained the binary64 sign and exponent fields, gave every test the
true solution's spacing and performed the comparisons exactly. We
required both endpoints from CAPD-MP to give the same rounded value.

| Reference | Bits | Changed scalar tests | False passes | Delayed first failures | Changed choices |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nearest, ties to even | 64 | 12,211 | 15 | 137 | 18 |
| Nearest, ties to even | 65 | 6,119 | 10 | 97 | 14 |
| Nearest, ties to even | 66 | 2,968 | 6 | 73 | 8 |
| Round to odd | 65 | 0 | 0 | 0 | 0 |
| Round to odd | 66 | 0 | 0 | 0 | 0 |

The scalar column counts positions out of 12,245 where some finite
binary64 candidate would change the answer. The next two columns
count the 624 distinct files. A delay includes only files rejected
by both tests. There were no false failures here. The last column
counts the 72 setting sweeps. See [all widths](results/guards.csv)
and [affected files and solver settings](results/guard_cases.csv).

### A test at a spacing change

The [proof](../../THEOREMS.md#would-extra-precision-work) predicts
exactly where rounding to odd with one extra bit can fail. To exercise
that case we constructed a separate [constant-acceleration problem](../examples/apex.json).
Write $u=2^{-52}$. With $x'=v/2$, $v'=-4$, $x(0)=3u/4$ and $v(0)=4$,
the position peaks at $x(1)=1+3u/4$. The 65-bit round-to-odd reference
is $1+u/2$. Radau returned $1-u/2$, exactly one ULP from that reference
and **1.25 ULP** from the solution.

We selected this run after varying the acceleration, velocity scale,
solver and requested tolerances. It is excluded from all counts above.
The [replay](guards.py) includes the two archived position words.
`FileApex.odd_false_pass` proves the opposing verdicts at the second
word. To recheck the file with AnTT, run

```sh
python3 -B oracle/study/guards.py --proof
```

Add `--solve` to rerun SciPy 1.18.1 Radau with `rtol=1e-10`
and `atol=1e-13`. A different build may change the output bits.

### All possible budgets

Let $C$ be the true score and $R$ the score against a nearest double,
both expressed in whole ticks and capped at $2^{64}$. The scores
differ on the verdict precisely for the following budgets.

* A false pass occurs for $R\le k<C$.
* A false failure occurs for $C\le k<R$.

[Ranges](results/ranges.csv) records both scores, the best attainable
score, the witness index and the **inclusive** endpoints for each distinct
file. [Partitions](results/partitions.csv) gives counts over contiguous
ranges of budgets. Together the rows cover every unsigned 64-bit budget
in each mode. The [distribution](results/disagreement.json) includes
the count within each factor of the best possible score. There is no
uniform probability weighting over budgets.

| Metric | Distinct files | Some false pass | Some false failure | Same verdict at every budget |
| --- | ---: | ---: | ---: | ---: |
| Local spacing | 624 | 327 | 287 | 10 |
| Absolute ticks | 471 | 202 | 222 | 47 |

The last column consists of saturated scores in this dataset. Having
some disagreement may mean a difference over only a few ticks.
The [margin theorem](../theory/src/Proxy.antt) bounds the width of
each disagreement interval by the error of the reference. For these
local-spacing tests it is always at most half an ULP.

A file can attain the smallest possible maximum error in ticks without
matching the nearest reference. In absolute ticks this happened for
15 of the 24 distinct optimal files, or 30 of the 102 optimal runs.
All 12 optimal files in the local-spacing tests matched the references.

### What if we keep a correction too?

[libc-test](https://github.com/kraj/libc-test/blob/b7ec467969a53756258778fa7d9b045f912d1c93/src/common/mtest.c#L55-L69)
uses a correction when testing math functions. We tried a similar
reference format in an exploratory comparison. For each nearest
binary64 value $r$ we stored a second floating-point number

$$
c=\mathrm{RN}\left(\frac{r-y}{\mathrm{ulp}(r)}\right).
$$

Both CAPD-MP endpoints had to round to the same $c$, using round to
nearest with ties to even. We reconstructed $r-c\cdot\mathrm{ulp}(r)$
and computed every error using exact rational arithmetic. The
correction size was the only change. This tests a reference format.
It does not run the libc-test implementation.

| Correction | Bits including $r$ | Changed local entries / 12,245 | Changed local scores / 624 | Changed absolute scores / 471 |
| --- | ---: | ---: | ---: | ---: |
| binary16 | 80 | 10,242 | 212 | 424 |
| binary32 | 96 | 3 | 0 | 248 |
| binary64 | 128 | 0 | 0 | 0 |

An entry changes if its tick brackets differ. A whole-file score
changes only if the maximum changes at tick resolution. Binary32
corrections were enough to reproduce every local score we observed.
Even so, there is a [distinguishing query](results/residual_queries.csv)
for each of the three changed local entries. At Duffing scalar 724,
testing the nearest word at 3,483 ticks gives a false pass. The
true cost is 3,484. The same file can have a larger error elsewhere.

For absolute error the binary32 corrections changed 8,840 of 10,189
entries. The largest score change was 12 ticks of size $2^{-80}$.
Binary64 corrections reproduced all entries in both modes on these
grids. None of the three correction sizes changed a verdict at exactly
one ULP on the archived files.

[The script](residuals.py) checks the [results per grid](results/residuals.csv).
The correction experiment relies on the saved multiprecision endpoints.
It is separate from the AnTT attestations against the nearest double.

## Inputs

* The [initial three systems](cases.py) were the Euler top, Lorenz
  and forced Duffing. The [protocol](PROTOCOL.md) records which outcomes
  were known when we chose the extended problems and sensitivity tests.
  The extra nine grids include two earlier development examples and
  seven new systems. The extended sweeps and the all-budget analysis are
  exploratory. No target is an advertised guarantee of the integrator.
* [The collector](collect.py) runs SciPy `solve_ivp` with RK23, RK45,
  DOP853, Radau, BDF and LSODA at relative tolerances $10^{-j}$ for
  $j=4,6,8,10,12,13$ and absolute tolerance $10^{-j-3}$. For heyoka
  we vary the working precision, the tolerance exponent
  $j=10,14,18,24,32$ and high-accuracy mode. The three precisions are
  binary64, extended with 64 significand bits, and binary128. We store
  all output as binary64. Each initial grid also has a
  [Rattle RK4 file](../../experiments/README.md).
* All state variables and the initial row count. The time grids are
  dyadic. The IVPs use exact rational data. Any rounding of inputs or
  coefficients in an external solver contributes to the measured error.
  The results concern the equations as specified. In particular the
  two stiff examples only cover the initial transient.
* [The initial archive](results/traces.json) and
  [the additional archive](results/extra/traces.json) give the file
  order, byte counts, SHA-256 digests and package versions. The compressed
  data are [here](results/traces.f64.gz) and [here](results/extra/traces.f64.gz).
  Use `extract.py PROBLEM SOLVER NEW_FILE` to recover one trace.
  [Every run](results/extended_runs.csv) includes its native return
  code or score, zero-based scalar index and comparison results.

## Independent integrations

On the first three systems we also compared to double-precision CAPD
order 20. For an enclosure $[l,u]$ and submitted $x$, a pass requires
$[l,u]\subseteq[x-a,x+a]$. A disjoint interval proves failure. We
mark the other cases unresolved. Any proved failure refutes the trace,
even with earlier unresolved samples.

| Absolute target | Pass | Fail | Unresolved with CAPD double | False passes with rounded reference |
| --- | ---: | ---: | ---: | ---: |
| $10^{-9}$ | 144 | 57 | 0 | 0 |
| $10^{-13}$ | 76 | 125 | 0 | 0 |
| Half the largest binary64 spacing on each grid | 40 | 161 | 72 | 2 |

The last row uses $2^{-54}$, $2^{-51}$ and $2^{-53}$ for the Euler
top, Lorenz and Duffing respectively. These absolute targets are
attainable. Rounding the reference moved the first failure for another
14 runs. In a separate Duffing test restricted to position and velocity,
18 runs passed and four more appeared to pass against the rounded file.
The [decisions](results/decisions.csv) and [summary](results/summary.json)
also cover a DOP853 reference and a [sensitivity sweep](results/sweep.csv)
on the same 201 trajectories.

We then used CAPD order 36 with 160-bit MPFR and target $10^{-40}$.
We retained both endpoints as exact dyadic rationals.
[The first driver](mp.cpp) reproduces the 13,086 pairs of cutoffs
in the nine full-state tests. [The extension](suite.cpp) independently
integrates the 12 specified IVPs. [Validation](validate.py) confirms
all 34,679 table entries across the 33 extended tests, including their
tick units. Both MPFR endpoints give the same nearest double at every
sample. Those reference files match the ones checked in AnTT. The
CAPD calculations are numerical cross-checks. None of their results
enters the proofs.

## Limits

We tried four pairs of Taylor degree and coefficient precision on the
same grids. [Coverage](results/coverage.csv) records the first failure
or completion of all 144 proposals. The original overly wide box
prevented a contraction estimate on Robertson kinetics. A [retry](results/retry.csv)
with padding $10^{-10}$ in place of $10^{-2}$ resolves this. The
compiler now retries the smaller padding before refusing.

We checked the first complete proposal for each model and mode.
Initially 27 passed and six hit the limit of 500 million kernel
steps per declaration on Kepler and the Brusselator. A [proved change
to fraction addition](../theory/src/Fractions.antt) avoids multiplying
denominators needlessly in polynomial products. All 33 now pass at the
same limit with unchanged generated sources and table bytes. The
[record](results/extended.json) preserves the first outcome using
[the original series operations](https://github.com/vicgalle/rattle-ode/blob/9302c90e7fd63876ba7f6a4a42df10933ceef3a3/oracle/theory/src/Series.antt).

| Test | Complete on the original grids | Complete on four times the horizon |
| --- | ---: | ---: |
| Fixed $10^{-9}$ | 12 | 10 |
| Absolute meter | 9 | 8 |
| Local-spacing meter | 12 | 10 |

The [longer grids](results/horizon.csv) are an exploratory **proposal**
test. No additional long-grid proofs are claimed. Van der Pol and the
Brusselator do not reach the longer horizon in local units. The absolute
meter refuses small nonintegral tick targets on Van der Pol, Robertson
and SIR even on the original grids. An incomplete proposal says nothing
about whether a solver could pass the test.

## Costs

On an Intel Xeon Silver 4214, for the nine initial full-state fixed
tests, proposing one table took 3.13–4.33 seconds and checking it from
source took 14.14–15.41 seconds. For the six meters the corresponding
ranges were 3.07–4.46 and 14.49–16.64 seconds. Each value is the
median of three runs. The general reader uses 16 bytes per scalar. The
[storage proofs](../../THEOREMS.md#how-much-information-does-a-test-need)
give sharp widths of 78 bits per independent local-spacing entry and
116 bits per absolute entry. [Packing](../README.md#store-a-meter-table)
reduced the twelve local tables from 195,920 to 119,394 bytes and the
nine absolute tables from 163,024 to 147,743 bytes. These counts include
padding at the end of each table and exclude metadata and gzip.
Expansion reproduced every original entry.

Scanning a passing buffer of 1,284–1,539 values took 2.09–2.88
microseconds per call with fixed cutoffs. The meter took 18.11–22.32
microseconds. These are medians of nine batches over the same in-memory
inputs. They exclude loading files, starting a process and compiling
Rattle. Checking a specific file with `attest` is a separate proof.

CAPD-MP computed and sampled the corresponding enclosures in 0.28–0.41
seconds per grid. It needs one integration per grid for all the
tolerances. It is an effective way to obtain tight reference values.
Our additional work proves the behavior for arbitrary input words and
checks the reader's implementation. [Raw measurements](results/timings.json)
include the timings and executable digests.

### Three ways to test at one ULP

We timed full scans of the same passing reference file on each of
the 12 grids. We computed two inclusive cutoffs per scalar directly
from the CAPD-MP endpoints and checked them against the packed test.
The meter answers the same question by comparing the score to 8,192
ticks. It also reports the score for use with other budgets.

| Reader | Total table bytes | Time per scalar in ns |
| --- | ---: | ---: |
| Two inclusive cutoffs | 195,920 | 1.575–1.988 |
| Packed one-ULP test | 99,498 | 2.891–3.454 |
| Local-spacing meter | 195,920 | 12.992–15.289 |

Two cutoffs gave the fastest scan. The packed reader used roughly
half the space. If the nearest doubles are already available, a
[two-bit supplement](../README.md#keep-an-existing-reference-file)
occupies 3,065 additional bytes across the 12 grids. We restored the
packed table exactly on each grid. The times exclude restoration.
The [timing record](results/one_ulp_timings.json) contains all nine
batches per grid and executable and input digests. Each batch visits
over a million scalars by repeating an in-memory scan on one pinned
CPU. The ranges above use the median batch on each grid.

### What if the tolerance changes?

We kept the 12 grids and chose [17 sets of budgets](results/resolutions.csv).
Each table can answer all the queries in its set. We ran each of the
795 files through each setting and checked the reported witness against
the original meter. All 13,515 comparisons agreed at every allowed
budget, including files that exceeded the maximum.

| Allowed ULP budgets | Bits per scalar | Bytes across 12 grids |
| --- | ---: | ---: |
| Integers 0 through 512 | 65 | 99,498 |
| Integers 0 through $2^{51}-1$ | 66 | 101,025 |
| Half ULPs | 66 | 101,025 |
| Sixteenths | 69 | 105,618 |
| Multiples of 1/8192 | 78 | 119,394 |

The [proof](../theory/src/Projection.antt) permits replacing each entry
with a representative that preserves the requested comparisons. In
11,808 scans the representative actually changed the raw fine score.
The CLI reports only supported budgets. These are storage sizes. Each
scan uses the 128-bit meter after expansion. The direct one-ULP scan
above uses a separate reader and reports the first failure.

## Reproduce

From `rattle/examples/ode` with Python 3.10 or later, the first nine
commands only use the standard library. The last requires [both AnTT
kernels on Linux](../../VERIFICATION.md#rechecking-the-mathematics).

```sh
study=oracle/study
python3 -B "$study/verify.py"
python3 -B "$study/validate.py"
python3 -B "$study/ranges.py"
python3 -B "$study/residuals.py"
python3 -B "$study/one_ulp.py"
python3 -B "$study/guards.py"
python3 -B "$study/resolutions.py"
python3 -B "$study/toy.py"
python3 -B "$study/pack.py"
python3 -B "$study/recheck.py" --jobs 8 --compare "$study/results/statements.json"
```

Both kernels checked 1,372 modules in this replay. The 1,501 selected
statements include 1,095 individual [file attestations](../theory/src/Receipt.antt)
on the 12 grids and one separate apex attestation. They verify the
expanded entries and queries for integer budgets through 512 ULP
and sixteenths of a ULP on every grid.
The [statement hashes](results/statements.json) identify each one by
problem, mode and the first 16 hexadecimal digits of the input SHA-256.

`verify.py` checks the original study. `validate.py` reconstructs the
extended tables, scores and MPFR comparisons. Pass `--binary PATH` to
also invoke the native reader on the 2,187 inputs. `ranges.py` checks
the deduplicated analysis. `residuals.py` runs the correction experiment.
`one_ulp.py` reconstructs the cutoffs, packed tables, supplements and
timed inputs. Add `--binary ../../bazel-bin/examples/ode/oracle/one/oneulp`
to check all 795 runs with the native packed reader.
`guards.py` replays the extra precision and setting choices.
`resolutions.py` checks integer maxima of 1, 2, 512 and $2^{51}-1$
and all 13 dyadic resolutions. Pass `--binary PATH` to run the native
meter on the expanded tables too. `toy.py` independently enumerates
the tests for a small format with 111 distinct finite values.
`pack.py` regenerates the packaged bytes and tests the
shorter encodings on all 21 meter tables.
`recheck.py` rebuilds the formal projects in a temporary directory.
Use `--tables-only` to omit individual file attestations.
The table and primary studies overlap. A repeated trace is counted once
in the all-budget analysis.

### Collect new data

Use an isolated Python environment with the versions in
[the index](results/traces.json). We used Python 3.14.6 on x86-64
Linux. Set `cpu` to an available CPU on your host. For an exact replay,
copy the existing `traces.*` files instead. New builds can change the
output bits.

```sh
work=$(mktemp -d)
out="$work/results"
taskset -c "$cpu" python3 -B "$study/collect.py" "$out"
taskset -c "$cpu" python3 -B "$study/collect.py" "$out/extra" --extra
```

Use the [CAPD revision and toolchain](../../experiments/README.md#repeat-the-timings)
with multiprecision enabled, MPFR 4.2.2 and GMP 6.3.0. Build the
[Rattle executables](../README.md#try-it) first.

```sh
git clone --branch v6.0.0 --depth 1 https://github.com/CAPDGroup/CAPD.git "$work/capd"
cmake -S "$work/capd" -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DCAPD_ENABLE_MULTIPRECISION=true
cmake --build "$work/build" -j 4
config="$work/build/bin/capd-config"
g++ $("$config" --cflags) "$study/mp.cpp" $("$config" --libs) -lmpfr -lgmp -o "$work/multi"
g++ $("$config" --cflags) "$study/suite.cpp" $("$config" --libs) -lmpfr -lgmp -o "$work/extended"
binary=../../bazel-bin/examples/ode/oracle/oracle
one=../../bazel-bin/examples/ode/oracle/one/oneulp
taskset -c "$cpu" python3 -B "$study/run.py" --binary "$binary" --mp "$work/multi" --out "$out" --traces "$out"
python3 -B "$study/verify.py" --out "$out" --write
python3 -B "$study/intervals.py" --binary "$work/extended" --out "$out/extended-mp"
python3 -B "$study/coverage.py" --out "$out/coverage.csv"
python3 -B "$study/coverage.py" --pad 1/10000000000 --only robertson --out "$out/retry.csv"
python3 -B "$study/coverage.py" --times 4 --auto --out "$out/horizon.csv"
python3 -B "$study/extend.py" --jobs 3 --profiles "$out" --out "$out/extended.json"
python3 -B "$study/validate.py" --binary "$binary" --out "$out" --write
python3 -B "$study/ranges.py" --out "$out" --write
python3 -B "$study/residuals.py" --out "$out" --write
taskset -c "$cpu" python3 -B "$study/one_ulp.py" --out "$out" --binary "$one" --baseline "$binary" --timings "$out/one_ulp_timings.json"
python3 -B "$study/one_ulp.py" --out "$out" --binary "$one" --write
python3 -B "$study/guards.py" --out "$out" --write
python3 -B "$study/resolutions.py" --out "$out" --binary "$binary" --write
python3 -B "$study/recheck.py" --jobs 8 --out "$out" --hashes "$out/statements.json"
```

The initial study reuses the archived Rattle words and double CAPD
enclosures from the [earlier experiment](../../experiments/README.md).
The native checker runs once per submitted trace for correctness. The
timing loop uses a passing high-precision trace and a low-accuracy RK45
trace to measure early exit separately.
