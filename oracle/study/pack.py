"""Create the small, offline benchmark pack from the checked study inputs."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
import tempfile

from cases import HERE, OUT
from compact import pack, unpack
from extend import selection
from coverage import problem
from problems import source
from validate import declarations, verified_source
from verify import require
from model import Model


def build(job):
    spec, record = job
    name, mode, _, _ = spec
    model = source(name)
    model.update(atol="1e-9", rtol=0)
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "problem.json"
        path.write_text(json.dumps(model))
        require(problem(name) == Model.load(path), "different IVP")
    _, table = verified_source(spec, record)
    info = {k: record[k] for k in ("bits", "order", "proof", "table", "table_bytes")}
    if mode != "fixed":
        info.update({k: record[k] for k in ("minimum", "example")})
    print(name, mode, len(table), flush=True)
    return name, mode, model, info, table


def make(results, out, jobs, write):
    records = declarations(results)
    tasks = [(s, records[s[0] + "-" + s[1]]) for s in selection(results)]
    catalog = {}
    data = bytearray()
    sizes = {"ulp": [0, 0], "absolute": [0, 0]}
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for name, mode, model, info, table in pool.map(build, tasks):
            spec = catalog.setdefault(name, {"problem": model, "tables": {}})
            require(
                spec["problem"] == model and mode not in spec["tables"],
                "catalog mismatch",
            )
            spec["tables"][mode] = {**info, "offset": len(data)}
            data.extend(table)
            if mode != "fixed":
                compact = pack(table, mode)
                require(unpack(compact, mode) == table, f"round trip {name} {mode}")
                sizes[mode][0] += len(table)
                sizes[mode][1] += len(compact)
    text = json.dumps(catalog, indent=2) + "\n"
    if write:
        out.mkdir(parents=True, exist_ok=True)
        (out / "catalog.json").write_text(text)
        (out / "tables.bin.gz").write_bytes(gzip.compress(bytes(data), mtime=0))
    else:
        require(text == (out / "catalog.json").read_text(), "catalog differs")
        require(
            data == gzip.decompress((out / "tables.bin.gz").read_bytes()),
            "table bytes differ",
        )
    print(len(tasks), "tables,", len(data), "bytes uncompressed")
    for mode, (raw, compact) in sizes.items():
        print(f"{mode}: {raw} bytes in memory, {compact} bytes packed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=OUT)
    parser.add_argument("--out", type=Path, default=HERE / "data")
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    make(args.results, args.out, args.jobs, args.write)
