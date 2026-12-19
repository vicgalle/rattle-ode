"""Input and output for the CAPD-MP check of the extended test set."""

import argparse
import gzip
from pathlib import Path
import subprocess

from problems import SUITE, model


def request(p):
    # Sending every coefficient as a parameter avoids decimal rounding
    # and makes the format independent of source variable names.
    coefficients = {}
    field = []
    for row in p.field:
        terms = []
        for c, *indices in row:
            factor = coefficients.setdefault(c, "p" + str(len(coefficients)))
            terms.append("*".join([factor, *("x" + str(i) for i in indices)]))
        field.append("+".join(terms))
    variables = ",".join("x" + str(i) for i in range(len(p.field)))
    expression = (
        f"par:{','.join(coefficients.values())};var:{variables};fun:{','.join(field)};"
    )
    header = f"{len(p.field)} {p.steps} {len(coefficients)} {expression}"
    numbers = [*coefficients, p.h, *p.initial]
    return (
        "\n".join([header, *[f"{a.numerator} {a.denominator}" for a in numbers]]) + "\n"
    )


def collect(out, binary):
    out.mkdir(parents=True, exist_ok=True)
    for name in SUITE:
        p = model(name)
        data = request(p)
        print(name, flush=True)
        run = subprocess.run(
            [binary], input=data.encode(), stdout=subprocess.PIPE, check=True
        )
        if len(run.stdout.splitlines()) != (p.steps + 1) * len(p.field):
            raise ValueError(f"{name} returned incomplete data")
        (out / (name + ".gz")).write_bytes(gzip.compress(run.stdout, mtime=0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    collect(args.out, args.binary)
