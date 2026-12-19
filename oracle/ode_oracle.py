"""Compile a verified ODE benchmark and check binary64 traces against it."""

import argparse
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

from certificate import HERE, digest, manifest, render, verify
from model import Model, propose, rank, value

FORMAT = "ode-oracle-v1"
DEFAULT_BINARY = HERE.parents[2] / "bazel-bin/examples/ode/oracle/oracle"
TABLE = "windows.bin"
SPEC = "problem.json"


def identify(p, k):
    j, column = divmod(k, len(p.observe))
    return f"step {j}, t={p.h*j}, {p.variables[p.observe[column]]}"


def information(p, windows):
    absent = [k for k, (lo, hi) in enumerate(windows) if lo > hi]
    print(f"{p.steps+1} times, {len(p.observe)} columns, {len(windows)} windows")
    if absent:
        print(
            f"{len(absent)} empty windows. First impossible value at {identify(p,absent[0])}."
        )
    else:
        print("Every requested value has a binary64 representative within tolerance.")


def build(spec, out, order, bits):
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
        proposal = propose(p, order, bits)
        (folder / TABLE).write_bytes(proposal.pack())
        blob = (folder / TABLE).read_bytes()
        source = manifest(folder)
        source.write_text(render(p, proposal, blob, bits))
        duration = time.perf_counter_ns() - start
        elapsed = verify(source)
        record = {
            "format": FORMAT,
            "order": order,
            "bits": bits,
            "files": {
                f: digest((folder / f).read_bytes())
                for f in (SPEC, TABLE, "src/Lib.antt")
            },
        }
        (folder / "receipt.json").write_text(json.dumps(record, indent=2) + "\n")
        folder.rename(out)
    except BaseException:
        shutil.rmtree(folder, ignore_errors=True)
        raise
    print(
        f"AnTT accepted {out}. Generated in {duration*1e-9:.3f} s, checked in {elapsed*1e-9:.3f} s."
    )
    information(p, proposal.windows)


def installed(folder, full=False):
    """Detect accidental changes. Audit before using a third-party installation."""
    record = json.loads((folder / "receipt.json").read_text())
    if record["format"] != FORMAT:
        raise ValueError("unrecognized table format")
    for f in (SPEC, TABLE, "src/Lib.antt") if full else (SPEC, TABLE):
        if digest((folder / f).read_bytes()) != record["files"][f]:
            raise ValueError(f"{folder/f} differs from the installation receipt")
    p = Model.load(folder / SPEC)
    blob = (folder / TABLE).read_bytes()
    if len(blob) != 16 * (p.steps + 1) * len(p.observe):
        raise ValueError("table shape disagrees with benchmark")
    return p, blob, record


def audit(folder):
    """Check the proof rebuilt from the stored bytes in a fresh local project."""
    p, blob, record = installed(folder, full=True)
    proposal = propose(p, record["order"], record["bits"])
    source = render(p, proposal, blob, record["bits"])
    if source != (folder / "src/Lib.antt").read_text():
        raise ValueError("the stored theorem differs from the current input and table")
    with tempfile.TemporaryDirectory() as tmp:
        proof = manifest(Path(tmp))
        proof.write_text(source)
        elapsed = verify(proof)
    print(f"AnTT rechecked {folder} in {elapsed*1e-9:.3f} s.")
    information(p, list(struct.iter_unpack("<QQ", blob)))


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


def check(args):
    p, blob, _ = installed(args.directory)
    if args.portable:
        state, k = portable(blob, args.trace.read_bytes())
        print("Using the unverified Python reader.", file=sys.stderr)
    else:
        binary = args.binary or os.environ.get("ODE_ORACLE") or DEFAULT_BINARY
        state, k = scan(binary, args.directory / TABLE, args.trace)
    if state == 0:
        print(f"PASS  All {k} samples meet the target.")
    elif state == 3:
        print(
            f"INVALID  Expected {len(blob)//2} trace bytes, found {args.trace.stat().st_size}."
        )
    else:
        with args.trace.open("rb") as stream:
            stream.seek(8 * k)
            actual = struct.unpack("<d", stream.read(8))[0]
        if state == 2:
            print(f"NONFINITE  {identify(p,k)} gave {actual}.")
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    new = commands.add_parser(
        "build", help="propose a table and prove it once with AnTT"
    )
    new.add_argument("problem", type=Path)
    new.add_argument("directory", type=Path)
    new.add_argument("--order", type=int, default=12)
    new.add_argument("--bits", type=int, default=144)
    replay = commands.add_parser(
        "audit", help="regenerate and verify an installation from its bytes"
    )
    replay.add_argument("directory", type=Path)
    run = commands.add_parser(
        "check", help="scan one solver trace using an installed table"
    )
    run.add_argument("directory", type=Path)
    run.add_argument("trace", type=Path)
    choice = run.add_mutually_exclusive_group()
    choice.add_argument(
        "--portable", action="store_true", help="use the unverified Python scanner"
    )
    choice.add_argument(
        "--binary", type=Path, help="path to the x86-64 Linux Rattle scanner"
    )
    args = parser.parse_args()
    try:
        if args.action == "build":
            build(args.problem, args.directory, args.order, args.bits)
        elif args.action == "audit":
            audit(args.directory)
        else:
            return check(args)
    except (
        OSError,
        ValueError,
        TypeError,
        KeyError,
        ArithmeticError,
        SyntaxError,
        struct.error,
    ) as error:
        print(f"Cannot {args.action}: {error}", file=sys.stderr)
        return 4
    return 0


if __name__ == "__main__":
    sys.exit(main())
