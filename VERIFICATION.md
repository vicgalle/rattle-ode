# What is verified

The numerical theorem is about a specified computation and a real
initial value problem. The Rattle build checks that programs implement
their contracts. Replaying a recording checks the connection to specific
values observed on Linux. Each claim has a different boundary.

## One example from end to end

For the driven Duffing oscillator, follow these definitions.

1. [`Systems.duffing`](analysis/src/Systems.antt) specifies the polynomial
   field, exact initial values, step size and an RK4 iteration using the
   operations from [`lab.Duffing`](lab/specs/Duffing.antt). For example,
   the real damping coefficient is $1/5$. The step uses a binary64 division,
   then a binary64 multiplication. The checker uses the specified order
   of operations, including the rounding of coefficients.
2. [`duffing::advance`](lab/src/duffing.rt) promises the result of that
   iteration. `sample` fixes $h=1/64$, caps the input at 80 steps and
   returns an absolute radius. `crossing` returns three **constants**
   defining a rational interval. The executable does no proof search.
3. [`DuffingTrace`](analysis/src/DuffingTrace.antt) proves existence,
   uniqueness, a continuous error bound for the reconstruction and a
   unique crossing. [`Driven`](analysis/src/Driven.antt) connects the
   polynomial lift to the externally forced equation.
   [`LabResults.duffing_sample`](analysis/src/LabResults.antt) proves
   that the returned radius covers every coordinate at every allowed
   index. The analysis and Rattle contracts import the same model sources.
4. The [study](experiments/README.md) asks for much tighter information
   than the public `sample` radius. [`TwoSided`](analysis/src/TwoSided.antt)
   certifies the maximum grid error from both sides. A witness shows
   that velocity at step 14 is the first failure. Even the displacement
   at step 80 misses $10^{-9}$. This conclusion
   would not follow from a failed upper-bound test alone.
5. The [driver](lab/src/study.rt) printed the unsigned binary64 words
   at every sample. For each recorded grid,
   [`Recording.Matches`](analysis/src/Recording.antt) checks two equalities.
   Encoding the model states gives precisely the listed words. Decoding the
   words gives precisely the model states. `Recording.transfer` transports
   both error bounds to that decoded table. `Recording.earliest` carries
   over the first failure together with its passing prefix. These theorems concern the
   literal integers in the generated proofs. Capturing the output, storing
   it in an archive and transcribing it into a proof are ordinary software
   operations that can be inspected and repeated.

## What the proof needs

- **The equation.** Read `field`, `initial`, the time scale, units and
  coordinate projection. The mathematics does not decide whether a
  physical experiment follows that model.
- **The run.** Bounds apply to the stated steps, grid and arithmetic.
  Changing the expression tree, fusing operations, changing the initial
  data or taking another step calls for a new check. The general
  [convergence results](THEOREMS.md#fixed-step-error-and-convergence)
  instead quantify over equations satisfying their stated hypotheses.
- **The solution class.** For the polynomial certificates the proof
  constructs a solution on the checked interval, including both endpoints.
  Uniqueness quantifies over [`Flow.IVP`](analysis/src/Flow.antt), using
  AnTT's `Deriv` with bounded value, slope and quadratic remainder.
  Enclosures between samples apply to the specified polynomial, not to
  arbitrary interpolations or internal RK stages.
- **The checker.** The proof uses AnTT's real-number library, its type
  theory and the native natural-number extension `nat`. The Python
  generators suggest data. The kernel checks the required equalities
  and inequalities. No CAPD result, Taylor reference value, symbolic
  solution of the top or timing is a hypothesis of the polynomial proofs.

## Tests of external solvers

The [oracle](oracle/README.md) has two independent inputs. The first
must be the exact byte serialization of a certified table. The other
can be any list of bytes. [The theorem](oracle/theory/src/Compile.antt)
applies to any result satisfying the [byte contracts](oracle/specs/Lib.antt).
The Rattle build checks the total scan and meter functions against
those contracts. Both handle malformed input lengths and nonfinite
values. The scan identifies the first failure. The meter returns a
score for all supported budgets and a witness.
The theorem uses the same specification file under a standalone AnTT
project name. It does not import a proof about the compiled process.

The [one-ULP reader](oracle/one/src/main.rt) has a separate total
`scan` function. [OneCheck](oracle/theory/src/OneCheck.antt) proves
that its [contract](oracle/one/specs/Lib.antt) gives the correct verdict
and first violation on a packed table. The generated `exact_bytes`
proof identifies the literal table with the serialization of the
certified ranks and signs. The two-bit supplement and the shorter
meter codes have mathematical decoding proofs. Their Python converters
are outside the logic. Check the restored bytes before using them.

For `--whole-ulps` and `--ulp-bits`, [Projection.specialize](oracle/theory/src/Projection.antt)
proves that the meter on an expanded table answers every permitted
query about the original IVP. The witness rules out every smaller
permitted budget. A raw score on an expanded table can differ from
the original. The Python front end restricts the queries, rounds the
displayed budget up to the chosen grid and checks digests. The generated
`reduced_entries` proof compares the literal expanded word pairs with
the mathematical projection. It does not verify the Python decoder.

The [optional attestation](oracle/theory/src/Receipt.antt) additionally
proves an individual result on a particular list of candidate words.
This proof constructs the meter postcondition directly and checks the
comparison against a nearest binary64 reference. It needs no assumption
about what the native program printed. The typed words still have to
correspond to the file you meant to test.

The formal problem is the generated AnTT model. Check the translation
from the chosen field, coefficients, time grid and output order.
Receipt hashes and file names are outside the logic. The checker cannot
tell whether a producer reported the intended times and units or ran
any solver at all. The reported accuracy concerns the exact mathematical
IVP and the actual bytes supplied, including any numerical errors made
by the producer.

## Rechecking the mathematics

Follow the [setup](README.md#try-the-proofs). From this library directory run

```sh
python3 -B tools/check.py --all
python3 -B oracle/test.py
```

This regenerates the proposed certificate sources for comparison, checks
the standalone projects without a proof cache, evaluates examples, parses
the Rattle files and runs negative tests. The negative tests temporarily
remove the closed-form top solution and also damage individual coefficients,
states, radii, event windows and proofs. A damaged case must fail at the
expected declaration. A parser error or timeout does not count.
The oracle tests also damage the scores, spacing, table entries,
packed ranks, signs, projected entries and error bounds of individual generated proofs.

A second route uses [`antt-core`][core] on Linux. Build both binaries
in the containing Rattle checkout. From this library directory run

```sh
(cd ../../../antt && cargo build --locked --release -p antt -p antt-core)
python3 -B experiments/recheck.py -j 4
python3 -B experiments/recheck.py -j 4 --study --compare experiments/results/statements.json
python3 -B oracle/study/recheck.py --jobs 8 --compare oracle/study/results/statements.json
```

The first replay covers the analysis library. The second includes the
recorded RK4 grids. The third covers the oracle study, including
the packed one-ULP tables, two budget grids per problem, the reference error conditions and the
[per-file results](oracle/study/README.md#all-possible-budgets).
Each starts with
an empty temporary cache, elaborates from source and feeds the resulting
terms to **both** AnTT kernels. The script permits only `nat`, requires
the selected statements by name and checks that no axioms are reported.
Statement hashes help spot a changed claim. Read the actual statements
to check their meaning. See [what AnTT acceptance means][accepted] and
the [scope of the core checker][core], including trusted code common to
the two kernels and the limitations of checking elaborated terms.

## Rechecking the implementation

Build and test the [whole Rattle programs](README.md#build-and-test)
on x86-64 Linux. The [lab](lab/BUILD.bazel), [oracle](oracle/BUILD.bazel)
and [oneulp](oracle/one/BUILD.bazel) targets request whole-program
optimization and disable fallback. Inspect the verdicts for the binaries
you use. A syntax check alone cannot verify a Rattle implementation.

Rattle verifies contracts on its intermediate representation (MIR).
The [backend theorem][backend] relates verified MIR to the model of an
x86-64 Linux process under its stated conditions. This relies on correct
source and contract translation, specifications, the checker, the driver,
build tools, caches, the bootstrapped compiler executable and the machine
model. Upstream documents [known limitations][threat], including front-end
miscompilations and resource or signal failures. The model assumes
x86-64-v3 and Linux 6.18 behavior. Our measurements ran on a Linux
7.0.0-44-generic host. We have no proof of that host against the model.

The console driver uses partial, unconfined I/O. Its contract does not
specify the transcript or its timing. The numerical analysis and native
build are separate checks. We make no end-to-end theorem about a Linux
process printing a particular string, its speed, or the absence of bugs
in the toolchain. The CAPD comparison, benchmark harness and independent
reference integration are empirical checks.

[accepted]: https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/antt/docs/what-accepted-says.md
[core]: https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/antt/docs/core-checker.md
[backend]: https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle/compiler/backend/refinement/README.md
[threat]: https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle/docs/THREAT_MODEL.md
