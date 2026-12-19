"""Compile a verified ODE benchmark and check binary64 traces against it."""

import argparse
import gzip
from decimal import Decimal, localcontext
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile
import time

import fixed_ulp
import resolution
from resolution import Budgets
from certificate import (
    HERE,
    digest,
    manifest,
    render,
    verify,
    with_reference_checks,
    with_claim,
    scores,
)
from model import Model, propose, rank, value, window
from ticks import (
    ULP_TICKS,
    MALFORMED,
    NONFINITE,
    OVERFLOW,
    encode,
    optimum,
    portable_score,
    ulps,
)

FORMAT = "ode-oracle-v1"
METER = "ode-meter-v1"
ULP = "ode-ulp-v1"
ONE = "ode-one-ulp-v1"
MODES = {
    FORMAT: None,
    METER: "absolute",
    ULP: "ulp",
    ONE: None,
    resolution.FORMAT: None,
}
TARGETS = "targets.bin"
ONE_TABLE = "one-ulp.bin"
EXAMPLE = "best.f64"
CANDIDATE = "candidate.f64"
DEFAULT_BINARY = HERE.parent.parent.parent / "bazel-bin/examples/ode/oracle/oracle"
ONE_BINARY = DEFAULT_BINARY.parent / "one/oneulp"
TABLE = "windows.bin"
SPEC = "problem.json"


def table_info(mode):
    if isinstance(mode, Budgets):
        return resolution.FORMAT, resolution.TABLE
    if mode == "one-ulp":
        return ONE, ONE_TABLE
    if mode == "ulp":
        return ULP, TARGETS
    return (METER, TARGETS) if mode else (FORMAT, TABLE)


def specialized(mode):
    return mode == "one-ulp" or isinstance(mode, Budgets)


def specialize(blob, mode):
    if isinstance(mode, Budgets):
        return mode.pack(blob)
    return fixed_ulp.pack(blob) if mode == "one-ulp" else blob


def save_profile(record, mode, blob):
    if isinstance(mode, Budgets):
        record["budgets"] = {"kind": mode.kind, "parameter": mode.parameter}
        record["expanded_sha256"] = digest(mode.expand(blob))


def identify(p, k):
    j, column = divmod(k, len(p.observe))
    return f"step {j}, t={p.h*j}, {p.variables[p.observe[column]]}"


def encoding(meter):
    if specialized(meter) or meter == "ulp":
        return ulps
    return encode if meter else window


def unit(meter):
    return "1/8192 ulp" if meter == "ulp" else "2^-80"


def summary_digest(record):
    # Also bind the units and minimum to the file digests. This is a
    # corruption check only. An independent audit re-proves those claims.
    data = {k: v for k, v in record.items() if k != "checksum"}
    return digest(json.dumps(data, sort_keys=True).encode())


def information(p, windows, meter=False, best=None):
    if isinstance(meter, Budgets):
        size = meter.size((p.steps + 1) * len(p.observe))
        print(
            f"{p.steps+1} times, {len(p.observe)} columns, {size} bytes at {meter.width} bits per sample."
        )
        print(
            f"Budgets from zero to {in_ulps(meter.maximum)} ULP in increments of {in_ulps(meter.stride)} ULP."
        )
        return
    if meter == "one-ulp":
        size = fixed_ulp.size((p.steps + 1) * len(p.observe))
        print(
            f"{p.steps+1} times, {len(p.observe)} columns, {size} bytes. Fixed budget of one ULP."
        )
        return
    if meter:
        print(
            f"{p.steps+1} times, {len(p.observe)} columns. One tick is {unit(meter)}."
        )
        print("The problem's atol and rtol are ignored in this mode.")
        if best == OVERFLOW:
            print("No binary64 trace can pass at a supported tolerance.")
        else:
            print(
                f"The best possible binary64 score is {best} ticks. Example in {EXAMPLE}."
            )
        return
    absent = [k for k, (lo, hi) in enumerate(windows) if lo > hi]
    print(f"{p.steps+1} times, {len(p.observe)} columns, {len(windows)} windows")
    if absent:
        print(
            f"{len(absent)} empty windows. First impossible value at {identify(p,absent[0])}."
        )
    else:
        print("Every requested value has a binary64 representative within tolerance.")


def catalog():
    return json.loads((HERE / "data/catalog.json").read_text())


def list_cases():
    print(f"{'Problem':15} {'Times':>6} {'Columns':>8} {'Step':>10}   Available tests")
    for name, item in catalog().items():
        p = item["problem"]
        print(
            f"{name:15} {p['steps']+1:6} {len(p['variables']):8} {p['step']:>10}   {', '.join(item['tables'])}"
            + (", one-ulp, whole-ulps, ulp-bits" if "ulp" in item["tables"] else "")
        )


def install(case, out, meter):
    """Unpack a table without a local compiler. Use audit to replay the proof."""
    cases = catalog()
    if case not in cases:
        raise ValueError(f"unknown benchmark {case}. Run list to see the choices")
    mode = "ulp" if specialized(meter) else (meter or "fixed")
    entry = cases[case]
    if mode not in entry["tables"]:
        raise ValueError(
            f"no {mode} table for {case}. Available tests are {', '.join(entry['tables'])}"
        )
    meta = entry["tables"][mode]
    start = meta["offset"]
    raw = gzip.decompress((HERE / "data/tables.bin.gz").read_bytes())
    blob = raw[start : start + meta["table_bytes"]]
    if digest(blob) != meta["table"]:
        raise ValueError("the packaged table differs from the catalog")
    if out.exists():
        raise ValueError(f"{out} exists, choose a fresh directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(dir=out.parent.resolve()))
    try:
        (folder / SPEC).write_text(json.dumps(entry["problem"], indent=2) + "\n")
        p = Model.load(folder / SPEC)
        kind, name = table_info(meter)
        data = specialize(blob, meter)
        (folder / name).write_bytes(data)
        files = [SPEC, name]
        record = {
            "format": kind,
            "order": meta["order"],
            "bits": meta["bits"],
            "source_sha256": meta["proof"],
        }
        save_profile(record, meter, data)
        if MODES[kind]:
            example, best, _, _ = optimum(blob)
            if best != meta["minimum"] or digest(example) != meta["example"]:
                raise ValueError("cannot reproduce the supplied optimum")
            (folder / EXAMPLE).write_bytes(example)
            files.append(EXAMPLE)
            record["minimum"] = best
        record["files"] = {f: digest((folder / f).read_bytes()) for f in files}
        record["checksum"] = summary_digest(record)
        (folder / "receipt.json").write_text(json.dumps(record, indent=2) + "\n")
        installed(folder, full=True)
        folder.rename(out)
    except BaseException:
        shutil.rmtree(folder, ignore_errors=True)
        raise
    print(
        f"Installed the packaged {case} table in {out}. Use audit to recheck the proof."
    )
    information(p, list(struct.iter_unpack("<QQ", blob)), meter, record.get("minimum"))


def build(spec, out, order, bits, meter=False):
    """Only make an installation visible after the proof has passed."""
    if out.exists():
        raise ValueError(f"{out} exists, choose a fresh directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    # Keep the project at its final depth, so relative mounts survive rename.
    folder = Path(tempfile.mkdtemp(dir=out.parent.resolve()))
    try:
        shutil.copyfile(spec, folder / SPEC)
        p = Model.load(folder / SPEC)
        start = time.perf_counter_ns()
        proposal = propose(p, order, bits, encoding(meter))
        kind, name = table_info(meter)
        data = proposal.pack()
        (folder / name).write_bytes(specialize(data, meter))
        blob = (folder / name).read_bytes()
        source = manifest(folder)
        if specialized(meter):
            base = render(p, proposal, data, bits, "ulp")
            prove = meter.proof if isinstance(meter, Budgets) else fixed_ulp.with_table
            source.write_text(prove(base, blob, p.steps))
        else:
            source.write_text(render(p, proposal, blob, bits, meter))
        duration = time.perf_counter_ns() - start
        elapsed = verify(source)
        files = [SPEC, name, "src/Lib.antt"]
        if MODES[kind]:
            example, best, _, _ = optimum(blob)
            (folder / EXAMPLE).write_bytes(example)
            files.append(EXAMPLE)
        record = {
            "format": kind,
            "order": order,
            "bits": bits,
            "files": {f: digest((folder / f).read_bytes()) for f in files},
        }
        save_profile(record, meter, blob)
        if MODES[kind]:
            record["minimum"] = best
        if meter:
            record["checksum"] = summary_digest(record)
        (folder / "receipt.json").write_text(json.dumps(record, indent=2) + "\n")
        folder.rename(out)
    except BaseException:
        shutil.rmtree(folder, ignore_errors=True)
        raise
    print(
        f"AnTT accepted {out}. Generated in {duration*1e-9:.3f} s, checked in {elapsed*1e-9:.3f} s."
    )
    information(p, proposal.windows, meter, record.get("minimum"))


def installed(folder, full=False, *, expand=False):
    """Detect accidental changes. Audit before using a third-party installation."""
    record = json.loads((folder / "receipt.json").read_text())
    if record["format"] not in MODES:
        raise ValueError("unrecognized table format")
    if record["format"] != FORMAT or "checksum" in record:
        if record.get("checksum") != summary_digest(record):
            raise ValueError("the installation receipt has changed")
    kind = record["format"]
    mode = Budgets(**record["budgets"]) if kind == resolution.FORMAT else None
    name = {ONE: ONE_TABLE, resolution.FORMAT: resolution.TABLE, FORMAT: TABLE}.get(
        kind, TARGETS
    )
    files = [SPEC, name]
    if full:
        if "claim" in record:
            if "source_sha256" in record or not MODES[record["format"]]:
                raise ValueError("invalid attestation receipt")
            files.append(CANDIDATE)
        if "source_sha256" not in record:
            files.append("src/Lib.antt")
        if MODES[record["format"]]:
            files.append(EXAMPLE)
    for f in files:
        if digest((folder / f).read_bytes()) != record["files"][f]:
            raise ValueError(f"{folder/f} differs from the installation receipt")
    p = Model.load(folder / SPEC)
    blob = (folder / name).read_bytes()
    n = (p.steps + 1) * len(p.observe)
    size = mode.size(n) if mode else (fixed_ulp.size(n) if kind == ONE else 16 * n)
    if len(blob) != size:
        raise ValueError("table shape disagrees with benchmark")
    if mode:
        expanded = mode.expand(blob)
        if digest(expanded) != record["expanded_sha256"]:
            raise ValueError("expanded table differs from the installation receipt")
        if expand:
            blob = expanded
    return p, blob, record


def show_claim(p, claim):
    m = claim["score"]
    ref = claim["reference"]
    print(f"Certified score {m} ticks. Witness at {identify(p,claim['witness'])}.")
    if m == OVERFLOW:
        print("The true score exceeds every supported budget.")
    print(f"Testing against best.f64 instead gives {ref} ticks.")
    low, high = sorted([m, min(ref, OVERFLOW)])
    if low == high:
        print("Both tests agree at every supported budget.")
    else:
        effect = "passes an inaccurate file" if ref < m else "rejects a passing file"
        print(f"For budgets {low} through {high-1}, comparison to best.f64 {effect}.")


def attest(directory, trace, out):
    """Prove a reading from the supplied data. Nothing is trusted from stdout."""
    if out.exists():
        raise ValueError(f"{out} exists, choose a fresh directory")
    p, blob, base = installed(directory)
    meter = MODES[base["format"]]
    if not meter:
        raise ValueError("attest needs a --meter or --ulp installation")
    candidate = trace.read_bytes()
    example, best, _, _ = optimum(blob)
    claim = scores(blob, example, candidate)
    proposal = propose(p, base["order"], base["bits"], encoding(meter))
    source = render(p, proposal, blob, base["bits"], meter)
    source = with_claim(
        with_reference_checks(source, p.steps, best), candidate, claim, p.steps
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(dir=out.parent.resolve()))
    try:
        shutil.copyfile(directory / SPEC, folder / SPEC)
        if Model.load(folder / SPEC) != p:
            raise ValueError("the problem changed during proof generation")
        (folder / TARGETS).write_bytes(blob)
        (folder / EXAMPLE).write_bytes(example)
        (folder / CANDIDATE).write_bytes(candidate)
        file = manifest(folder)
        file.write_text(source)
        elapsed = verify(file)
        record = {k: base[k] for k in ("format", "order", "bits")}
        files = [SPEC, TARGETS, EXAMPLE, CANDIDATE, "src/Lib.antt"]
        record.update(
            minimum=best,
            claim=claim,
            files={f: digest((folder / f).read_bytes()) for f in files},
        )
        record["checksum"] = summary_digest(record)
        (folder / "receipt.json").write_text(json.dumps(record, indent=2) + "\n")
        folder.rename(out)
    except BaseException:
        shutil.rmtree(folder, ignore_errors=True)
        raise
    print(f"AnTT accepted {out} in {elapsed*1e-9:.3f} s. Each tick is {unit(meter)}.")
    show_claim(p, claim)


def audit(folder, nearest=False):
    """Check the proof rebuilt from the stored bytes in a fresh local project."""
    p, blob, record = installed(folder, full=True)
    if record["format"] in (ONE, resolution.FORMAT):
        if nearest:
            raise ValueError("--nearest requires a meter and a reference file")
        # A compact table is not invertible. Rebuild the meter from the IVP
        # and make the kernel prove that it yields these literal bytes.
        proposal = propose(p, record["order"], record["bits"], ulps)
        base = render(p, proposal, proposal.pack(), record["bits"], "ulp")
        if record["format"] == ONE:
            mode = "one-ulp"
            source = fixed_ulp.with_table(base, blob, p.steps)
            detail = "the packed bytes"
        else:
            mode = Budgets(**record["budgets"])
            source = mode.proof(base, blob, p.steps)
            detail = "all expanded entries and supported budgets"
        if "source_sha256" in record:
            if digest(base.encode()) != record["source_sha256"]:
                raise ValueError(
                    "the regenerated meter differs from the packaged proof"
                )
        elif source != (folder / "src/Lib.antt").read_text():
            raise ValueError(
                "the stored theorem differs from the current input and table"
            )
        with tempfile.TemporaryDirectory() as tmp:
            proof = manifest(Path(tmp))
            proof.write_text(source)
            elapsed = verify(proof)
        print(f"AnTT rechecked {folder} in {elapsed*1e-9:.3f} s, including {detail}.")
        information(p, None, mode)
        return
    meter = MODES[record["format"]]
    proposal = propose(p, record["order"], record["bits"], encoding(meter))
    source = render(p, proposal, blob, record["bits"], meter)
    if meter:
        example, minimum, _, _ = optimum(blob)
        if minimum != record["minimum"] or example != (folder / EXAMPLE).read_bytes():
            raise ValueError("the stored minimum or witness differs from the theorem")
    if "claim" in record:
        candidate = (folder / CANDIDATE).read_bytes()
        claim = scores(blob, example, candidate)
        if claim != record["claim"]:
            raise ValueError("the reported scores or indices differ from the input")
        source = with_claim(
            with_reference_checks(source, p.steps, minimum), candidate, claim, p.steps
        )
    if "source_sha256" in record:
        if digest(source.encode()) != record["source_sha256"]:
            raise ValueError("the regenerated theorem differs from the packaged proof")
    elif source != (folder / "src/Lib.antt").read_text():
        raise ValueError("the stored theorem differs from the current input and table")
    if nearest and "claim" not in record:
        if not meter:
            raise ValueError("--nearest requires a meter and a reference file")
        source = with_reference_checks(source, p.steps, minimum)
    with tempfile.TemporaryDirectory() as tmp:
        proof = manifest(Path(tmp))
        proof.write_text(source)
        elapsed = verify(proof)
    print(f"AnTT rechecked {folder} in {elapsed*1e-9:.3f} s.")
    if "claim" in record:
        show_claim(p, claim)
    if nearest or "claim" in record:
        print(
            "Each value in best.f64 is nearest to the exact solution. Either value is allowed at a tie."
        )
    information(
        p, list(struct.iter_unpack("<QQ", blob)), meter, minimum if meter else None
    )


def portable(blob, trace):
    """An ordinary Python port for systems that cannot run the Linux binary."""
    if not blob or len(blob) % 16 or len(blob) != 2 * len(trace):
        return 3, 0
    for i, ((lo, hi), (x,)) in enumerate(
        zip(
            struct.iter_unpack("<QQ", blob),
            struct.iter_unpack("<d", trace),
            strict=True,
        )
    ):
        if not math.isfinite(x):
            return 2, i
        if not lo <= rank(x) <= hi:
            return 1, i
    return 0, len(trace) // 8


def scan(binary, table, trace):
    run = subprocess.run([binary, table, trace], text=True, stdout=subprocess.PIPE)
    if run.returncode not in range(4):
        raise ValueError(f"checker exited with code {run.returncode}")
    status, k = map(int, run.stdout.strip().split())
    if run.returncode != status or k < 0:
        raise ValueError("unexpected scanner reply")
    return status, k


def measure(binary, table, trace):
    run = subprocess.run(
        [binary, table, trace, "meter"], text=True, stdout=subprocess.PIPE
    )
    if run.returncode != 0:
        raise ValueError(f"meter exited with code {run.returncode}")
    ticks, k = map(int, run.stdout.strip().split())
    if not 0 <= ticks <= MALFORMED or k < 0:
        raise ValueError("unexpected meter reply")
    return ticks, k


def in_ulps(ticks):
    # A u64 divided by 2^13 has at most 29 decimal digits.
    with localcontext() as ctx:
        ctx.prec = 40
        return format(Decimal(ticks) / ULP_TICKS, "f")


def ulp_budget(text):
    n = Fraction(text) * ULP_TICKS
    if n.denominator != 1 or not 0 <= n < OVERFLOW:
        raise ValueError("--max-ulps needs a multiple of 1/8192 in the supported range")
    return int(n)


def show_score(p, blob, trace, ticks, k, maximum, best, meter, profile=None):
    if ticks == MALFORMED:
        print(
            f"INVALID  Expected {len(blob)//2} trace bytes, found {trace.stat().st_size}."
        )
        return 3
    if k >= len(blob) // 16:
        raise ValueError("bad witness index")
    where = identify(p, k)
    if ticks == NONFINITE:
        print(f"NONFINITE  {where}.")
        return 2
    if profile:
        # The raw score is for a representative. We can only report
        # its comparisons with this profile's allowed budgets.
        ticks = profile.score(ticks)
        if ticks == OVERFLOW:
            print(
                f"FAIL  Witness at {where} exceeds {in_ulps(profile.maximum)} ULP, the largest supported budget."
            )
            return 1
        print(
            f"SCORE  Smallest passing budget is {in_ulps(ticks)} ULP. Witness at {where}."
        )
        if ticks:
            print(
                f"Maximum error is in ({in_ulps(ticks - profile.stride)}, {in_ulps(ticks)}] ULP."
            )
        if maximum is not None:
            if ticks > maximum:
                print(f"FAIL  Witness exceeds {in_ulps(maximum)} ULP.")
                return 1
            print(f"PASS  All samples meet the budget of {in_ulps(maximum)} ULP.")
        return 0
    if ticks == OVERFLOW:
        print(f"OUT OF RANGE  No supported tolerance passes. Witness at {where}.")
        return 1
    print(f"SCORE  {ticks} ticks of size {unit(meter)}. Witness at {where}.")
    if ticks == 0:
        print("All samples are exact.")
    elif meter == "ulp":
        print(f"Maximum error is in ({in_ulps(ticks-1)}, {in_ulps(ticks)}] ULP.")
    else:
        print(f"Maximum error is in ({ticks-1}, {ticks}] ticks.")
    if ticks < best:
        raise ValueError("score below the minimum, audit this installation")
    if ticks == best:
        print("This score is optimal among all binary64 traces.")
    if maximum is not None:
        if ticks > maximum:
            print(f"FAIL  Witness exceeds {maximum} ticks.")
            return 1
        print(f"PASS  All samples meet the budget of {maximum} ticks.")
    return 0


def check(args):
    p, blob, record = installed(args.directory, expand=True)
    profile = (
        Budgets(**record["budgets"]) if record["format"] == resolution.FORMAT else None
    )
    if args.max_ulps is not None:
        if record["format"] != ULP and not profile:
            raise ValueError("--max-ulps requires a local-spacing meter")
        args.max_ticks = ulp_budget(args.max_ulps)
    binary = args.binary or os.environ.get("ODE_ORACLE") or DEFAULT_BINARY
    if args.portable:
        print("Using the unverified Python reader.", file=sys.stderr)
    if profile and args.max_ticks is not None and not profile.supports(args.max_ticks):
        raise ValueError(
            f"this table requires multiples of {in_ulps(profile.stride)} ULP from zero to {in_ulps(profile.maximum)} ULP"
        )
    if MODES[record["format"]] or profile:
        if args.max_ticks is not None and not 0 <= args.max_ticks < OVERFLOW:
            raise ValueError("--max-ticks must fit in an unsigned 64-bit integer")
        if args.portable:
            result = portable_score(blob, args.trace.read_bytes())
        elif profile:
            with tempfile.TemporaryDirectory() as work:
                table = Path(work) / TARGETS
                table.write_bytes(blob)
                result = measure(binary, table, args.trace)
        else:
            result = measure(binary, args.directory / TARGETS, args.trace)
        return show_score(
            p,
            blob,
            args.trace,
            *result,
            args.max_ticks,
            record.get("minimum"),
            MODES[record["format"]],
            profile,
        )
    if args.max_ticks is not None:
        raise ValueError("--max-ticks needs a table built with --meter or --ulp")
    one = record["format"] == ONE
    if args.portable:
        reader = fixed_ulp.portable if one else portable
        state, k = reader(blob, args.trace.read_bytes())
    elif one:
        binary = args.binary or os.environ.get("ODE_ONEULP") or ONE_BINARY
        state, k = scan(binary, args.directory / ONE_TABLE, args.trace)
    else:
        state, k = scan(binary, args.directory / TABLE, args.trace)
    if state == 0:
        target = "the one-ULP budget" if one else "the target"
        print(f"PASS  All {k} samples meet {target}.")
    elif state == 3:
        print(
            f"INVALID  Expected {8 * (p.steps + 1) * len(p.observe)} trace bytes, found {args.trace.stat().st_size}."
        )
    else:
        with args.trace.open("rb") as stream:
            stream.seek(8 * k)
            actual = struct.unpack("<d", stream.read(8))[0]
        if state == 2:
            print(f"NONFINITE  {identify(p,k)} gave {actual}.")
        elif one:
            print(
                f"FAIL  {identify(p,k)} gave {actual!r}, more than one ULP from the solution."
            )
        else:
            lo, hi = struct.unpack_from("<QQ", blob, 16 * k)
            reason = (
                f"accepted range [{value(lo)!r}, {value(hi)!r}]"
                if lo <= hi
                else "no binary64 number can meet this tolerance"
            )
            print(f"FAIL  {identify(p,k)} gave {actual!r}, {reason}.")
        print(f"All {k} earlier scalar values pass.")
    return state


def options(group):
    group.add_argument(
        "--whole-ulps",
        metavar="K",
        type=int,
        help="all integer ULP budgets from zero through K (1 to 2^51-1)",
    )
    group.add_argument(
        "--ulp-bits",
        metavar="P",
        type=int,
        help="budgets at increments of 2^-P ULP (1 to 13 fractional bits)",
    )
    group.add_argument(
        "--one-ulp",
        action="store_const",
        const="one-ulp",
        dest="meter",
        help="use a 65-bit test for the first error exceeding one ULP",
    )
    group.add_argument(
        "--ulp",
        action="store_const",
        dest="meter",
        const="ulp",
        help="measure maximum error in 1/8192 of a local binary64 ULP",
    )
    group.add_argument(
        "--meter",
        action="store_const",
        const="absolute",
        help="measure maximum absolute error instead of testing atol and rtol",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("list", help="list packaged benchmarks and test modes")
    fetch = commands.add_parser("install", help="unpack a benchmark without compiling")
    fetch.add_argument("name")
    fetch.add_argument("directory", type=Path)
    options(fetch.add_mutually_exclusive_group())
    new = commands.add_parser(
        "build", help="propose a table and prove it once with AnTT"
    )
    new.add_argument("problem", type=Path)
    new.add_argument("directory", type=Path)
    new.add_argument(
        "--order",
        type=int,
        help="Taylor order, default 12 for windows or 16 for the meter",
    )
    options(new.add_mutually_exclusive_group())
    new.add_argument(
        "--bits",
        type=int,
        help="fractional bits (default 144 for windows or 192 for meters)",
    )
    replay = commands.add_parser(
        "audit", help="regenerate and verify an installation from its bytes"
    )
    replay.add_argument("directory", type=Path)
    replay.add_argument(
        "--nearest",
        action="store_true",
        help="also prove nearest rounding of every entry in best.f64 and optimality as a reference",
    )
    claim = commands.add_parser(
        "attest",
        help="prove the score of a concrete, finite trace and compare it with a nearest reference",
    )
    claim.add_argument("directory", type=Path)
    claim.add_argument("trace", type=Path)
    claim.add_argument("out", type=Path)
    run = commands.add_parser(
        "check", help="scan one solver trace using an installed table"
    )
    run.add_argument("directory", type=Path)
    run.add_argument("trace", type=Path)
    budget = run.add_mutually_exclusive_group()
    budget.add_argument("--max-ulps", help="require a maximum ULP error, e.g. 1 or 1/2")
    budget.add_argument(
        "--max-ticks",
        type=int,
        help="require a meter score no larger than this integer",
    )
    choice = run.add_mutually_exclusive_group()
    choice.add_argument(
        "--portable", action="store_true", help="use the unverified Python scanner"
    )
    choice.add_argument(
        "--binary", type=Path, help="path to the x86-64 Linux Rattle scanner"
    )
    args = parser.parse_args()
    try:
        if args.action in ("install", "build"):
            if args.whole_ulps is not None:
                args.meter = Budgets("whole", args.whole_ulps)
            elif args.ulp_bits is not None:
                args.meter = Budgets("dyadic", args.ulp_bits)
        if args.action == "list":
            list_cases()
        elif args.action == "install":
            install(args.name, args.directory, args.meter)
        elif args.action == "build":
            order = args.order if args.order is not None else (16 if args.meter else 12)
            bits = args.bits if args.bits is not None else (192 if args.meter else 144)
            build(args.problem, args.directory, order, bits, args.meter)
        elif args.action == "attest":
            attest(args.directory, args.trace, args.out)
        elif args.action == "audit":
            audit(args.directory, args.nearest)
        else:
            return check(args)
    except (
        OSError,
        ValueError,
        TypeError,
        KeyError,
        ArithmeticError,
        SyntaxError,
        EOFError,
        struct.error,
    ) as error:
        print(f"Cannot {args.action}: {error}", file=sys.stderr)
        return 4
    return 0


if __name__ == "__main__":
    sys.exit(main())
