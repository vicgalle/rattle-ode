# Test the output of an ODE solver

Save the values your solver reports as doubles. You can check them against
the real solution of the initial value problem, even when you have no
formula for that solution.

You can ask for the first sample outside a tolerance or measure the
largest error on the grid. The [12 packaged problems](data/catalog.json)
are ready to use. You can also [compile your own](#define-a-test).

## Try it

Here is a real test case. One integration of the stiff Van der Pol
oscillator appears to meet a 256 ULP target when compared with a reference
file. It misses the target on the final velocity.

From the root of this repository, with Python 3.10 or later, run

```sh
work=$(mktemp -d)
tool=oracle/ode_oracle.py
python3 -B "$tool" list
python3 -B "$tool" install vdp "$work/test" --ulp
python3 -B oracle/study/extract.py vdp heyoka-f64-14-std "$work/run.f64"
python3 -B "$tool" check "$work/test" "$work/run.f64" --portable
```

```text
SCORE  2099646 ticks of size 1/8192 ulp. Witness at step 256, t=1/256, v.
Maximum error is in (256.3043212890625, 256.304443359375] ULP.
```

One tick is a small fraction of the spacing between doubles. A budget
of 256 ULP is $256 \cdot 8192 = 2097152$ ticks. To turn this into a
regression test, add `--max-ulps 256` or `--max-ticks 2097152`.
The command exits with
status 1 on this file. The same test with `"$work/test/best.f64"` passes.

`--portable` uses an **unverified Python reader**. It needs only the
standard library. For the verified Rattle functions, [build
Rattle](../README.md#build-and-test) on x86-64 Linux and run
the following in the Rattle workspace.

```sh
bazel build //examples/ode/oracle:oracle //examples/ode/oracle/one:oneulp
```

Then omit `--portable`. Use `--binary PATH` for a custom location,
or set `ODE_ONEULP` for the one-ULP test and `ODE_ORACLE` for the rest.

## Find the first error over one ULP

Suppose your solver must stay within one unit in the last place (ULP)
at each output time. A rounded reference can hide the first error.
Try this on a 20-variable model of a chemical reaction.

```sh
chem=$(mktemp -d)
tool=oracle/ode_oracle.py
python3 -B "$tool" install brusselator "$chem/first" --one-ulp
python3 -B oracle/study/extract.py brusselator heyoka-ext-14-std "$chem/b.f64"
python3 -B "$tool" check "$chem/first" "$chem/b.f64" --portable
```

```text
FAIL  step 40, t=5/16, u3 gave 0.9608351954559761, more than one ULP from the solution.
All 803 earlier scalar values pass.
```

Exit status 1 is expected. Comparing against a nearest double would
accept all 2,580 values. To find the **size** of the worst error, run

```sh
python3 -B "$tool" install brusselator "$chem/measure" --ulp
python3 -B "$tool" check "$chem/measure" "$chem/b.f64" --portable
```

The maximum is about 1.405 ULP. Its witness comes later, at step 70
in `u1`. With [AnTT installed](../README.md#try-the-proofs), run
`python3 -B "$tool" audit "$chem/first"` to check the packed table
against the equation. That proof covers every future input file on
this grid.

## Supply your own output

After `install`, open `problem.json` in the destination directory.
Solve that problem from the specified initial state at time zero. Save
one row at each time $0,h,\ldots,Nh$, including both endpoints. Use
the order in `variables`, or in `observe` when present. Write each
value as a little-endian IEEE binary64 number. Omit headers, times and
padding. For a NumPy array indexed by time then variable, use
`values.astype("<f8").tofile(path)`.

Here is a [SciPy adapter](solve_ivp.py). The tolerances passed to
`solve_ivp` control its local error estimates. Our test measures the
actual errors at the requested times.

```sh
python3 -B oracle/solve_ivp.py "$work/test/problem.json" "$work/scipy.f64" \
    --method Radau --rtol 1e-10 --atol 1e-13
python3 -B "$tool" check "$work/test" "$work/scipy.f64" --portable
```

You can supply output from any language. The checker has no way to tell
which program produced a file or whether it used the right times or units.

## Pick an accuracy test

Use the same option with `install` or `build`.

| Option | Test | Result |
| --- | --- | --- |
| Default | Absolute plus relative tolerance at each sample | Pass or first failure in time, then column order |
| `--one-ulp` | One local binary64 spacing at each sample | Pass or first failure in the same order |
| `--whole-ulps K` | All integer budgets from 0 to K ULP | Smallest passing budget or a sample exceeding K |
| `--ulp-bits P` | Multiples of $2^{-P}$ ULP | Smallest passing budget or a sample exceeding the range |
| `--ulp` | Maximum error in units of local binary64 spacing | One tick per 1/8192 of a spacing |
| `--meter` | Maximum absolute error | One tick per $2^{-80}$ |

The default test requires every value $x$ for coordinate $i$ at time $jh$
to satisfy

$$
\lvert x-y_i(jh)\rvert \le a + r\lvert y_i(jh)\rvert .
$$

Here $y$ is the **exact solution**. The packaged tests use `atol=1e-9`
and `rtol=0`. The other modes ignore those fields. In all ULP tests the spacing
at an exact nonzero $y$ is $2^{\max(-1074,\lfloor\log_2 |y|\rfloor-52)}$.
At zero it is $2^{-1074}$. At a power of two this convention uses the
spacing on the side of larger magnitude. If the true sample is zero,
even the smallest positive normal double exceeds the supported local
budgets. A fixed tolerance with a positive absolute term can be more
useful near zero.

The full meters (`--ulp` and `--meter`) return the smallest whole number of ticks covering every
sample. A score $s>0$ bounds the maximum scaled error in $(s-1,s]$.
The reported sample rules out **every smaller budget**. Other samples
can tie it. The score need not identify the largest unrounded error.
Zero means all samples are exact.

Each full meter also supplies `best.f64` and proves the smallest possible
budget over *all* binary64 files on this grid. You can use this to check
whether a proposed tolerance is attainable. Other files may achieve
the same score. To verify that the example also uses a nearest double
at each sample, run `audit --nearest`.

| Exit from `check` | Meaning |
| ---: | --- |
| 0 | All values pass, or a score was returned without a budget. |
| 1 | The budget was exceeded, or the score exceeds every supported budget. |
| 2 | A nonfinite value was detected. |
| 3 | The stream has the wrong size. |
| 4 | The command could not complete. |

The default and one-ULP tests stop at the first failure. A meter reads the whole
file and reports a nonfinite value in preference to any finite error.
With `--ulp` the `--max-ulps` option accepts exact multiples of 1/8192, including
`1/2` and `1.5`. Budgets run from zero through $2^{64}-1$ ticks. Above that range a
meter still supplies a sample that defeats every supported budget.

## Choose the ULP budgets

Suppose your test suite sets thresholds in whole ULPs. You can try
different thresholds on the same small table. For the [Van der Pol
run](#try-it), the smallest passing integer budget is 257 ULP.

```sh
python3 -B "$tool" install vdp "$work/whole" --whole-ulps 512
python3 -B "$tool" check "$work/whole" "$work/run.f64" --max-ulps 257 --portable
```

The table takes 4,177 bytes for 514 samples. Checking with `--max-ulps 256`
fails at the final velocity. A request for 256.5 or 513 ULP falls outside
the chosen budgets and exits with status 4. To resolve fractions, try

```sh
python3 -B "$tool" install vdp "$work/fine" --ulp-bits 4
python3 -B "$tool" check "$work/fine" "$work/run.f64" --portable
```

This table takes 4,434 bytes. It places the maximum error in
$(256.25,256.3125]$ ULP. The reported sample rules out every smaller
**allowed** budget. It can differ from the first failure.

* Choose `--whole-ulps K` for $1\le K\lt 2^{51}$. Each entry takes 65
  bits through `K=4404498413076` and 66 bits above that.
* Choose `--ulp-bits P` for 1 to 13 fractional bits. Each entry takes
  $65+P$ bits and supports all multiples of $2^{-P}$ below $2^{51}$ ULP.
  In both modes `--max-ticks` still counts units of 1/8192 ULP.

These widths are [optimal for independent entries](../THEOREMS.md#choosing-the-budget-grid).
The command expands `budgets.bin` in memory before applying the meter.
Run `audit` to prove that the expanded entries give the correct tests
for the chosen budgets. For `attest`, `best.f64` or a score at the full
resolution, install `--ulp`.

## Publish a checkable result

With [AnTT installed](../README.md#try-the-proofs), you can check the
packaged table locally and prove a result for the actual file you
supplied. AnTT can run this on a machine without the Rattle compiler.

```sh
python3 -B "$tool" audit "$work/test" --nearest
python3 -B "$tool" attest "$work/test" "$work/run.f64" "$work/proof"
python3 -B "$tool" audit "$work/proof"
```

For the example above, a reader comparing against `best.f64` would
accept the file for every budget from 2,097,152 through 2,099,645
ticks. Each of those decisions is wrong. The [attestation](theory/src/Receipt.antt)
proves both scores and the consequences for every supported budget.

Share the entire proof directory. It contains the candidate, the
table, a reference, the problem, a receipt and the generated theorem.
A recipient can review `problem.json` and `src/Lib.antt` and run `audit`
in a trusted checkout. This reconstructs the proof from the data in a
fresh project. Attestation currently requires a full meter, a complete finite
candidate and a successful nearest-value check on `best.f64`. The normal
scan has none of these additional proof costs.

## Keep an existing reference file

The one-ULP reader works directly on `one-ulp.bin`. It uses 65 bits per
scalar, with padding only at the end of the file. If you already share
the nearest doubles, you can send just two extra bits per scalar.
Use the two installations from the [Brusselator example](#find-the-first-error-over-one-ulp).

```sh
ref="$chem/measure/best.f64"
python3 -B oracle/fixed_ulp.py supplement "$ref" "$chem/first/one-ulp.bin" "$chem/extra"
python3 -B oracle/fixed_ulp.py restore "$ref" "$chem/extra" "$chem/first.bin"
cmp "$chem/first/one-ulp.bin" "$chem/first.bin"
```

These 645 bytes complete the 2,580-word reference. You need the
certified table to create them. A nearest double alone cannot tell you
which correction to use. The [proof](theory/src/Supplement.antt) covers
the two-bit code. The Python converter is unverified. Compare the
restored file with the certified bytes or their trusted digest.

## Store a meter table

If you want to send a table to another machine, you can pack it first.
The [storage proofs](../THEOREMS.md#how-much-information-does-a-test-need)
give the minimum fixed width of an independent entry. Local spacing
needs 78 bits per sample and absolute error needs 116. The scanner
uses 128 bits in memory for either metric.

To try this on the Van der Pol table above, run

```sh
python3 -B oracle/compact.py pack ulp "$work/test/targets.bin" "$work/test.bits"
python3 -B oracle/compact.py unpack ulp "$work/test.bits" "$work/restored.bin"
cmp "$work/test/targets.bin" "$work/restored.bin"
```

Use `absolute` in both commands for a table built with `--meter`.
The bit stream contains only the entries, low bit first, with zero
padding in the final byte. Keep the mode, model, proof and receipt
separately. The [Python packer](compact.py) checks that expansion
matches its input. Its byte handling is unverified. After transport,
check the expanded file against the original receipt before using it.
The normal `install` command handles the packaged tables directly.

## Define a test

The [logistic example](examples/logistic.json) uses absolute and relative
tolerances together.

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

```sh
python3 -B "$tool" build oracle/examples/logistic.json "$work/logistic"
python3 -B oracle/solve_ivp.py "$work/logistic/problem.json" "$work/y.f64"
python3 -B "$tool" check "$work/logistic" "$work/y.f64" --portable
```

* Write one polynomial per state variable. Use integer constants, addition,
  subtraction, multiplication, division by a nonzero constant and
  nonnegative integer powers. Use `**` for powers.
* Give initial values, step and tolerances as integers or quoted rationals.
  Quoted decimals are exact. The step must be positive. Tolerances
  are nonnegative. `rtol` defaults to zero.
* To test a subset of the state, set `"observe": ["x", "v"]` in the
  [Duffing problem](examples/duffing.json). Supply just those two
  columns. The proof still handles the full system.

The compiler can refuse a problem. For an unresolved boundary, try
`--order 20 --bits 224`. A smaller step may help if the contraction
test fails, but changes the reporting grid. Exact ties can remain
unresolved. Both meters need a precise tick bracket. If a target is
exactly on a tick and its enclosure still has positive radius, increasing
the precision alone may never settle it. All compact ULP tests use the
same brackets as `--ulp`. The absolute meter supports targets up to $2^{34}$ in
magnitude and requires targets below $2^{-15}$ in magnitude to be
exact ticks. Use `--ulp` for small concentrations and variables crossing
zero. The local meter requires $\lvert y\rvert\lt 2^{1024}$. It can
certify a nearest **finite** value even beyond the largest finite
double. See the [refusal study](study/README.md#limits).

A proof that a test is impossible gives more information than a compiler
refusal. At the [Duffing precision target](examples/precision.json)
of $5\cdot10^{-17}$, AnTT proves that **no binary64 number** is close
enough to the velocity at $t=5/256$. This is the first of 94 impossible
samples out of 1,284.

## What to trust

Python proposes a polynomial for each step. AnTT checks its residual,
a Lipschitz bound in a tube and the error carried from the previous
step. It constructs a solution and proves uniqueness in the stated
solution class. The same theorem links sample values to a 16-byte
table entry and the [Rattle reader's contract](specs/Lib.antt).

For `--one-ulp` AnTT also proves that the [packed bytes](theory/src/OneBytes.antt)
give the same one-ULP decisions. For `--whole-ulps` and `--ulp-bits` it
checks the [expanded entries](theory/src/Projection.antt). The Python
conversion is outside the proof. The verified [scan and meter](src/main.rt)
and [packed reader](one/src/main.rt) operate on byte slices. The
proof assumes they receive the certified table. The
command line, I/O, file identity, JSON translation and intended model
remain separate checks. An install extracts a previously checked table.
The hashes detect accidental changes. Run `audit` before relying on
an unfamiliar installation. Accuracy is guaranteed only at grid times.

The [proof guide](../THEOREMS.md#tests-of-external-solvers) gives the
theorems. See [verification assumptions](../VERIFICATION.md) for the
kernel and compiler boundaries and the [study](study/README.md) for
experiments, reference data and replay commands.
