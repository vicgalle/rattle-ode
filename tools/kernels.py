"""Check generated libraries in a fresh cache, then replay both AnTT kernels."""

import os
from pathlib import Path
import re
import shutil
import subprocess

from tableau import antt


def replay(folder, jobs, roots, names, limit):
    core = os.getenv("ANTT_CORE") or str(
        Path(shutil.which(antt()) or antt()).with_name("antt-core")
    )
    cache = folder / "cache"
    cache.mkdir()
    env = dict(os.environ, ANTT_CACHE_DIR=str(cache))
    flags = ["-j", str(jobs), "--step-limit", str(limit)]
    for root in roots:
        subprocess.run([antt(), "check", *flags, root], env=env, check=True)

    print("Checking the elaborated terms in the main and proved kernels.", flush=True)
    show = [arg for name in names for arg in ("--show", name)]
    run = subprocess.run(
        [
            core,
            "--kernel",
            "both",
            "--allow-native-ext",
            "nat",
            "--hashes",
            *flags,
            *show,
            cache,
        ],
        text=True,
        stdout=subprocess.PIPE,
    )
    if run.returncode:
        print(run.stdout[-3000:])
        run.check_returncode()
    items = re.findall(
        r'content hash of the statement of "([^"]+)": ([a-f0-9]{64})', run.stdout
    )
    if set(name for name, _ in items) != set(names) or len(items) != len(names):
        raise ValueError("the core checker did not report every requested theorem")
    if run.stdout.count("axioms: none") != len(
        names
    ) or not run.stdout.rstrip().endswith("passed"):
        raise ValueError("incomplete core check")
    for line in run.stdout.splitlines():
        if line.startswith("kernel:") or " modules checked" in line:
            print(line)
    print(f"Both kernels passed. No axioms for the {len(names)} selected declarations.")
    return dict(items)
