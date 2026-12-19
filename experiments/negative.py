"""Check that deliberate errors in the study proofs are rejected."""

from pathlib import Path
import re
import subprocess
import tempfile

import accuracy
import recordings
from proofs import LIMIT, project
from tableau import antt
from witnesses import DUFFING, LORENZ


def test(file, code, theorem=None):
    file.write_text(code)
    run = subprocess.run(
        [antt(), "check", "--step-limit", str(LIMIT), "--no-cache", file],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if theorem is None:
        if run.returncode:
            raise RuntimeError(run.stdout[-3000:])
        return
    if run.returncode != 1 or not re.search(
        rf"TypeMismatch: in \x60{theorem}\x60", run.stdout
    ):
        raise RuntimeError(f"expected a type error at {theorem}:\n{run.stdout[:1800]}")
    print(f"Rejected a broken proof at {theorem}.", flush=True)


def main():
    raw = recordings.recordings(Path(__file__).resolve().parent / "results")
    with tempfile.TemporaryDirectory() as work:
        file = project(Path(work))
        # Change only the sign bit of the initially zero sine coordinate.
        test(file, recordings.render(DUFFING, 4, 20, raw))
        raw["duffing-4"]["states"][0][0][3] ^= 1 << 63
        test(file, recordings.render(DUFFING, 4, 20, raw), "matches")

        guide, code = accuracy.proposal(LORENZ)
        test(file, code)
        # Tighten the upper bound by one dyadic unit. The maximum witness
        # can no longer satisfy the universal test on the grid.
        gap = re.search(r"pub error8 : .+ \(dyadic (\d+)\) bound", code).group(1)
        test(file, code.replace(f"dyadic {gap}", f"dyadic {int(gap)-1}"), "error8")
        # Pretend step 113 is the first failure. The upper test on
        # the previous prefix must detect the actual failure at 112.
        first = guide["grids"][2]["first"]
        if first["step"] != 112:
            raise ValueError("update the first-violation mutation")
        old = " 112 (some false)\nunfolding val computes\nfirst10"
        pos = " 111 (some false) omega tt tt tt tt"
        if code.count(old) != 1 or code.count(pos) != 1:
            raise ValueError("the first-violation declaration changed")
        bad = code.replace(old, old.replace("112", "113")).replace(
            pos, pos.replace("111", "112")
        )
        test(file, bad, "first10")
        # A factor of exactly 16 as a lower bound fails for this pair.
        low = accuracy.rational(accuracy.RATIO_LOW)
        test(file, code.replace(low, "(16 // 1)"), "ratio8")


if __name__ == "__main__":
    main()
