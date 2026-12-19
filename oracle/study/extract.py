"""Copy one of the recorded solver runs for a reproducible test."""

import argparse
from pathlib import Path
from cases import OUT, NAMES, traces
from problems import SUITE


def extract(name, solver, out, results=OUT):
    if name in NAMES:
        group = traces(results)[name]
    else:
        group = traces(results / "extra", SUITE[len(NAMES) :], 66)[name]
    if solver not in group:
        raise ValueError(
            f"Unknown run for {name}. Available runs are " + ", ".join(group)
        )
    with out.open("xb") as stream:
        stream.write(group[solver])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("problem", choices=SUITE)
    parser.add_argument("solver")
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    try:
        extract(args.problem, args.solver, args.destination)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
