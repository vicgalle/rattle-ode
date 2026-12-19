"""Recheck the ODE models from source. No native Rattle build is needed."""

import argparse
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from certificates import materialize as certificates
from tableau import ROOT, antt, materialize

PROJECTS = (
    "specs",
    "compare/specs",
    "growth/specs",
    "fp/specs",
    "lab/specs",
    "motion/specs",
    "analysis/src",
    "oracle/specs",
    "oracle/one/specs",
    "oracle/theory/src",
)
REPO = ROOT.parents[2]


def invoke(*args):
    return subprocess.run(
        [antt(), *args], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
    )


def success(result):
    if result.returncode:
        print(result.stdout, file=sys.stderr)
        raise SystemExit(result.returncode)
    return result.stdout


def check(jobs):
    materialize(check=True)
    print("Dormand–Prince generated sources agree.", flush=True)
    certificates(check=True)
    print("All three trace certificates agree with the generator.", flush=True)
    # Formatting works on the native proof files too. Their generated
    # imports only become available during a Rattle build.
    success(invoke("fmt", "--check", *sorted(ROOT.rglob("*.antt"))))
    total = 0
    extensions = set()
    for directory in PROJECTS:
        flags = ("--no-cache", "-j", jobs, ROOT / directory)
        result = invoke("report", *flags)
        if result.returncode:
            # Use AnTT's human-readable diagnostics for a failed proof.
            success(invoke("check", *flags))
            raise SystemExit(f"AnTT report failed for {directory}")
        report = json.loads(result.stdout)
        trust = report["trust"]
        counts = report["sums"]
        if (
            report["verdict"] != "accepted"
            or counts["not_admitted"]
            or counts["files_that_are_no_modules"]
            or trust["assumed"]
            or trust["on_trust_by_module"]
            or trust["cached_with_natives"]
        ):
            raise SystemExit(f"Incomplete AnTT check for {directory}")
        for module in report["modules"]:
            if (
                not module["kernel_checked"]
                or module["holes"]["declarations"]
                or module["verdict"] != "accepted"
            ):
                raise SystemExit(f"Incomplete AnTT check for {module['name']}")
            if module["unused_use"] and module["library"] == report["only"]:
                print(f"Unused imports in {module['name']}: {module['unused_use']}")
        extensions.update(trust["native_extensions"])
        total += counts["admitted"]
        print(
            f"{directory}   {counts['modules']} modules   "
            f"{counts['admitted']} declarations",
            flush=True,
        )
    print(
        f"Kernel checked {total} declarations, no holes or assumed declarations. "
        f"Native extensions used: {', '.join(sorted(extensions)) or 'none'}.",
        flush=True,
    )


def decimal(match):
    """Render a finite AnTT Float exactly as a binary64 Python float."""
    sign, mantissa, tag, exponent = match.groups()
    power = int(exponent) if tag == "pos" else -int(exponent) - 1
    value = math.ldexp(int(mantissa), power)
    return repr(-value if sign == "true" else value)


def evaluate():
    finite = re.compile(
        r"(?:RattleIeee\.Float\.)?fin (?:std\.Bool\.)?(true|false) (\d+) "
        r"\((?:RattleIntegers\.Integer\.)?(pos|negsuc) (\d+)\)"
    )
    for path, name, label in (
        (
            "analysis/src/Motion.antt",
            "demo",
            "Motion (steps, position numerator, denominator)",
        ),
        ("analysis/src/Checks.antt", "example", "Two steps (midpoint, RK4)"),
        ("analysis/src/Examples.antt", "fixed", "Growth (midpoint, RK4, DP5)"),
        (
            "analysis/src/LabResults.antt",
            "demo",
            "Lorenz at t=1/8 and Duffing at t=5/4 (state, absolute radius)",
        ),
        (
            "lab/specs/Top.antt",
            "window",
            "Euler top reversal (lower numerator, upper numerator, denominator)",
        ),
        (
            "lab/specs/Lorenz.antt",
            "window",
            "Lorenz y=3 (lower numerator, upper numerator, denominator)",
        ),
        (
            "lab/specs/Duffing.antt",
            "window",
            "Duffing x=0 (lower numerator, upper numerator, denominator)",
        ),
        (
            "analysis/src/TopCertificate.antt",
            "demo",
            "Euler top (y at 70/64, y at 71/64, absolute radius)",
        ),
        (
            "analysis/src/CertifiedSolvers.antt",
            "demo",
            "Certified RK4 (half time, too tight, full time)",
        ),
        (
            "analysis/src/Examples.antt",
            "adaptive",
            "Adaptive growth (ticks, value) for RK2 and DP5",
        ),
        (
            "analysis/src/Examples.antt",
            "refused",
            "Rejected at one tick (ticks, value)",
        ),
        (
            "analysis/src/Examples.antt",
            "physical",
            "Reaction, populations, oscillator at t=1, 9, 1",
        ),
        (
            "analysis/src/Examples.antt",
            "implicit",
            "Picard and decay after 16, 323, 324 steps",
        ),
        (
            "analysis/src/Flight.antt",
            "demo",
            "Displacement (16 steps, 32 steps, 32 steps with shifted origin)",
        ),
        (
            "analysis/src/BlindSpot.antt",
            "blind",
            "Zero tolerance (ticks, value), exact value 17",
        ),
    ):
        answer = success(invoke("nf", "--no-cache", ROOT / path, name))
        print(label, finite.sub(decimal, answer.strip().splitlines()[-1]), flush=True)


def parse():
    """Ask the reference grammar to parse each Rattle source as bytes."""
    with tempfile.TemporaryDirectory() as work:
        project = Path(work)
        (project / "src").mkdir()
        (project / "antt-project.json").write_text(
            json.dumps(
                {
                    "name": "ParseOde",
                    "mounts": {
                        "RattleReference": str(REPO / "rattle/reference"),
                        "std": str(REPO / "antt/lib"),
                    },
                    "native-extensions": ["nat", "char", "string"],
                }
            )
        )
        test = project / "src/Lib.antt"
        for path in sorted(ROOT.rglob("*.rt")):
            data = path.read_bytes()
            chunks = (
                "[ " + ", ".join(map(str, data[i : i + 36])) + " ]"
                for i in range(0, len(data), 36)
            )
            expression = " ++\n    ".join(chunks)
            test.write_text(f"""from RattleReference.Names.Declarations use parse_items
from RattleReference.Prelude use Text, accepted, refused, true, false, Bool, [], ◌∷◌, ◌++◌
abbrev source : Text
source = {expression}
abbrev parsed : Bool
parsed = elim (parse_items source tt) [ accepted _ ↦ true | refused _ ↦ false ]
""")
            attempt = invoke("nf", "--no-cache", test, "parsed")
            if attempt.returncode:
                print(f"Could not run grammar on {path}", file=sys.stderr)
                success(invoke("check", "--no-cache", test))
            result = success(attempt)
            if result.strip().splitlines()[-1] != "true":
                raise SystemExit(f"Reference grammar rejected {path}")
            print(f"Parsed {path.relative_to(ROOT)}", flush=True)


# Each mutant must reach the intended theorem and be rejected there.
# Parse errors, timeouts and exhausted kernel budgets do not count.
MUTATIONS = (
    (
        "analysis/src/Flight.antt",
        "witness_step = 32",
        "witness_step = 31",
        "analysis/src/Flight.antt",
        "fine",
    ),
    (
        "analysis/src/Flight.antt",
        "9007199254740992 +ℕ j",
        "9007199254740993 +ℕ j",
        "analysis/src/Flight.antt",
        "reference",
    ),
    (
        "analysis/src/Flight.antt",
        "tolerance = 1 // 2",
        "tolerance = 1 // 1",
        "analysis/src/Flight.antt",
        "exceeds",
    ),
    (
        "lab/specs/Duffing.antt",
        "amplitude = div binary64 (fin false 3 (pos 0))",
        "amplitude = div binary64 (fin false 1 (pos 0))",
        "analysis/src/DuffingTrace.antt",
        "block0",
    ),
    (
        "analysis/src/DuffingTrace.antt",
        "15 state16 (dyadic 3600843390184900)\nunfolding",
        "15 state16 (dyadic 3600843390184899)\nunfolding",
        "analysis/src/DuffingTrace.antt",
        "block0",
    ),
    (
        "analysis/src/DuffingTrace.antt",
        "6766427847999435",
        "6766427847999434",
        "analysis/src/DuffingTrace.antt",
        "block0",
    ),
    (
        "lab/specs/Duffing.antt",
        "1126895443281",
        "1126895400000",
        "analysis/src/DuffingTrace.antt",
        "event",
    ),
    (
        "lab/specs/Duffing.antt",
        "radius = fin false 1 (negsuc 24)",
        "radius = fin false 1 (negsuc 25)",
        "analysis/src/LabResults.antt",
        "duffing_limit",
    ),
    (
        "analysis/src/Systems.antt",
        "lit (neg (8 // 3))",
        "lit (neg (9 // 3))",
        "analysis/src/LorenzTrace.antt",
        "block0",
    ),
    (
        "analysis/src/TopTrace.antt",
        "above (model.field coordinate) (1 // 4)",
        "above (model.field coordinate) (1 // 2)",
        "analysis/src/TopTrace.antt",
        "block0",
    ),
    (
        "analysis/src/Driven.antt",
        "ω = rat (6 // 5)",
        "ω = rat (7 // 5)",
        "analysis/src/Driven.antt",
        "clock",
    ),
    (
        "lab/specs/Top.antt",
        "(109861228, 109861230, 100000000)",
        "(109861229, 109861230, 100000000)",
        "analysis/src/TopEvent.antt",
        "refine",
    ),
    (
        "analysis/src/TopCheck.antt",
        "(3 // 1000)",
        "(1 // 1000)",
        "analysis/src/TopCheck.antt",
        "block0",
    ),
    (
        "analysis/src/Lorenz.antt",
        "598678 // 100000",
        "598679 // 100000",
        "analysis/src/Lorenz.antt",
        "endpoint",
    ),
    (
        "lab/specs/Lorenz.antt",
        "rho = fin false 7 (pos 2)",
        "rho = fin false 29 (pos 0)",
        "analysis/src/LorenzCheck.antt",
        "block0",
    ),
    (
        "analysis/src/LorenzCheck.antt",
        "epsilon = 1 // 100000000",
        "epsilon = 1 // 10000000000",
        "analysis/src/LorenzCheck.antt",
        "block0",
    ),
    (
        "lab/specs/Top.antt",
        "mul binary64 h (mul binary64 p.2 p.0)",
        "mul binary64 m (mul binary64 p.2 p.0)",
        "analysis/src/TopCheck.antt",
        "block0",
    ),
    (
        "fp/specs/Lib.antt",
        "rate = rate44;",
        "rate = rate48;",
        "analysis/src/CertifiedSolvers.antt",
        "rk4_growth",
    ),
    (
        "fp/specs/Lib.antt",
        "le radius tol",
        "le radius radius",
        "analysis/src/CertifiedSolvers.antt",
        "too_tight",
    ),
    (
        "specs/Methods.antt",
        "(plus k3 k3)",
        "k3",
        "analysis/src/OrderFour.antt",
        "order_four",
    ),
    (
        "specs/DormandPrince.antt",
        "true 2187 6784",
        "false 2187 6784",
        "analysis/src/OrderFive.antt",
        "order_five",
    ),
    (
        "specs/Adaptive.antt",
        "(left, h / 2, y)",
        "(left - h, h / 2, y)",
        "specs/Adaptive.antt",
        "rejected",
    ),
    (
        "specs/Methods.antt",
        "kick next mid",
        "kick x mid",
        "analysis/src/Verlet.antt",
        "reversible",
    ),
    (
        "analysis/src/Stages.antt",
        "u = 1 // 2251799813685248",
        "u = 1 // 1152921504606846976",
        "analysis/src/Stages.antt",
        "second_error",
    ),
    (
        "lab/specs/Lib.antt",
        "sub binary64 one p.1",
        "sub binary64 one p.0",
        "analysis/src/PredatorPrey.antt",
        "endpoint",
    ),
    (
        "analysis/src/PhaseError.antt",
        "32212582409 // 2061584302080",
        "1 // 64",
        "analysis/src/PhaseError.antt",
        "local",
    ),
    (
        "analysis/src/ScalarStages.antt",
        "rho = 1 // 140737488355328",
        "rho = 1 // 9007199254740992",
        "analysis/src/ScalarStages.antt",
        "rk4_error",
    ),
    (
        "fp/specs/Lib.antt",
        "plus y (slope f h z)",
        "plus z (slope f h z)",
        "analysis/src/RoundedPicard.antt",
        "stagnates",
    ),
    (
        "oracle/theory/src/Storage.antt",
        "→ states ≤n m",
        "→ states <n m",
        "oracle/theory/src/Storage.antt",
        "required_codes",
    ),
    (
        "oracle/theory/src/LocalStorage.antt",
        "((2 ^ 64) -n (2 ^ 53) -n 1) +n 1",
        "((2 ^ 64) -n (2 ^ 53) -n 1) +n 2",
        "oracle/theory/src/LocalStorage.antt",
        "count_states",
    ),
    (
        "oracle/theory/src/LocalStorage.antt",
        "Fits states (2 ^ 78) (λ i. i)",
        "Fits states (2 ^ 77) (λ i. i)",
        "oracle/theory/src/LocalStorage.antt",
        "optimal",
    ),
    (
        "oracle/theory/src/OneUlp.antt",
        "2 ^ 65 - 2 ^ 54 + 4087",
        "2 ^ 65 - 2 ^ 54 + 4086",
        "oracle/theory/src/OneUlp.antt",
        "count_states",
    ),
    (
        "oracle/theory/src/OneUlp.antt",
        "Fits states (2 ^ 65) (λ i. i)",
        "Fits states (2 ^ 64) (λ i. i)",
        "oracle/theory/src/OneUlp.antt",
        "optimal",
    ),
    (
        "oracle/theory/src/Supplement.antt",
        "→ 2 ≤ width",
        "→ 3 ≤ width",
        "oracle/theory/src/Supplement.antt",
        "storage",
    ),
    (
        "oracle/theory/src/Resolution.antt",
        "2 ^ p * count) + 1",
        "2 ^ p * count) + 2",
        "oracle/theory/src/Resolution.antt",
        "count_states",
    ),
    (
        "oracle/theory/src/Resolution.antt",
        "width p = 65 + p",
        "width p = 64 + p",
        "oracle/theory/src/Resolution.antt",
        "limits",
    ),
    (
        "oracle/theory/src/WholeUlps.antt",
        "4090 * k",
        "4089 * k",
        "oracle/theory/src/WholeUlps.antt",
        "count_states",
    ),
    (
        "oracle/theory/src/WholeUlps.antt",
        "upper_target k = lower_target k + 8192",
        "upper_target k = lower_target k + 4096",
        "oracle/theory/src/WholeUlps.antt",
        "strict",
    ),
    (
        "oracle/theory/src/WholeUlps.antt",
        "Safe k z = split k z ≡ true → rest z ≤ 8192",
        "Safe k z = split k z ≡ true → rest z < 8192",
        "oracle/theory/src/WholeUlps.antt",
        "one_guard",
    ),
    (
        "oracle/theory/src/WholeUlps.antt",
        "→ Rounded k 4096 w y",
        "→ Rounded k 8192 w y",
        "oracle/theory/src/WholeUlps.antt",
        "two_guards",
    ),
    (
        "oracle/theory/src/Projection.antt",
        "(out.0 ≤n k) ↔ Meets",
        "(out.0 <n k) ↔ Meets",
        "oracle/theory/src/Projection.antt",
        "read",
    ),
    (
        "analysis/src/RoundedDecay.antt",
        "run 323 ≡ fin false 1 (negsuc 1072)",
        "run 323 ≡ fin false 0 (pos 0)",
        "analysis/src/RoundedDecay.antt",
        "last_positive",
    ),
)


def negative_tests():
    with tempfile.TemporaryDirectory() as work:
        copy = Path(work) / "ode"
        shutil.copytree(
            ROOT, copy, ignore=shutil.ignore_patterns(".git", "__pycache__")
        )
        for manifest in copy.rglob("antt-project.json"):
            # Keep internal mounts relative so all tests see only the modified copy.
            config = json.loads(manifest.read_text())
            origin = (ROOT / manifest.relative_to(copy)).parent
            for name, mount in config.get("mounts", {}).items():
                target = (origin / mount).resolve()
                if target != ROOT and ROOT not in target.parents:
                    config["mounts"][name] = str(target)
            manifest.write_text(json.dumps(config))
        # The numerical enclosure and zero crossing must still check when
        # the optional analytical solution is completely unavailable.
        formula = copy / "analysis/src/EulerTop.antt"
        saved = formula.read_text()
        formula.write_text("-- No closed form.\n")
        success(invoke("check", "--no-cache", copy / "analysis/src/TopEvent.antt"))
        success(invoke("check", "--no-cache", copy / "analysis/src/LabResults.antt"))
        formula.write_text(saved)
        print("Verified the Euler top reversal without the closed form.", flush=True)

        for file, before, after, theorem_file, theorem in MUTATIONS:
            path = copy / file
            source = path.read_text()
            if source.count(before) != 1:
                raise SystemExit(f"Update mutation in {file} for {theorem}")
            path.write_text(source.replace(before, after))
            result = invoke("check", "--no-cache", copy / theorem_file)
            path.write_text(source)
            expected = (
                rf"\b(?:TypeMismatch|RewriteNoOccurrence|TacticRefused): in `{theorem}`"
            )
            if result.returncode != 1 or not re.search(expected, result.stdout):
                print(result.stdout, file=sys.stderr)
                raise SystemExit(
                    f"Expected a failed proof of {theorem} after modifying {file}"
                )
            print(f"Rejected a broken {file} at {theorem}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "-j", "--jobs", type=int, default=4, help="parallel AnTT checks per library"
    )
    parser.add_argument(
        "--examples", action="store_true", help="evaluate the model examples"
    )
    parser.add_argument("--parse", action="store_true", help="check the Rattle grammar")
    parser.add_argument(
        "--negative", action="store_true", help="require selected mutations to fail"
    )
    parser.add_argument(
        "--all", action="store_true", help="also run all optional checks"
    )
    args = parser.parse_args()
    check(str(args.jobs))
    if args.examples or args.all:
        evaluate()
    if args.parse or args.all:
        parse()
    if args.negative or args.all:
        negative_tests()


if __name__ == "__main__":
    main()
