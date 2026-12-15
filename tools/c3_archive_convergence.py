#!/usr/bin/env python3
"""Audit convergence stops and archive bounded fresh/repeat runs."""

import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil


def compare_histories(left, right):
    with left.open(newline="") as stream:
        a = list(csv.DictReader(stream))
    with right.open(newline="") as stream:
        b = list(csv.DictReader(stream))
    if len(a) != len(b):
        return {"matching": False, "reason": "different row counts"}
    maximum = 0.0
    matching = True
    for x, y in zip(a, b):
        if x.keys() != y.keys():
            return {"matching": False, "reason": "different columns"}
        for key in x:
            if x[key] == y[key]:
                continue
            try:
                p, q = float(x[key]), float(y[key])
            except ValueError:
                matching = False
                continue
            maximum = max(maximum, abs(p - q))
            matching &= math.isclose(p, q, rel_tol=1e-10, abs_tol=1e-12)
    return {"matching": bool(matching), "maximum_absolute_difference": maximum,
            "byte_identical": left.read_bytes() == right.read_bytes()}


def archive(source, destination):
    destination.mkdir(parents=True, exist_ok=True)
    runs = {}
    for status in sorted(source.glob("*.execution.json")):
        name = status.name.removesuffix(".execution.json")
        execution = json.loads(status.read_text())
        run = source / name
        target = destination / name
        target.mkdir(exist_ok=True)
        shutil.copy2(status, target / "execution.json")
        if (source / f"{name}.log").is_file():
            shutil.copy2(source / f"{name}.log", target / "runner.log")
        hashes = {}
        if run.is_dir():
            for item in run.iterdir():
                if not item.is_file() or ".design." in item.name:
                    continue
                if item.suffix == ".vtu":
                    digest = hashlib.sha256()
                    with item.open("rb") as original, (target / (item.name + ".gz")).open("wb") as raw:
                        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as compressed:
                            while chunk := original.read(1024**2):
                                digest.update(chunk)
                                compressed.write(chunk)
                    hashes[item.name] = digest.hexdigest()
                else:
                    shutil.copy2(item, target / item.name)
        runs[name] = dict(execution, uncompressed_sha256=hashes)
        if (run / "scale-manifest.json").is_file():
            csv_paths = [p for p in run.glob("*.csv") if
                         not any(s in p.name for s in (".linear-solves.", ".design."))]
            if csv_paths:
                with csv_paths[0].open(newline="") as stream:
                    rows = list(csv.DictReader(stream))
                if rows:
                    runs[name]["last_history_row"] = rows[-1]
    comparisons = {}
    for name in runs:
        if not name.endswith("-fresh"):
            continue
        stem = name.removesuffix("-fresh")
        repeat = stem + "-repeat"
        if repeat not in runs:
            continue
        histories = []
        for run_name in (name, repeat):
            paths = [p for p in (source / run_name).glob("*.csv")
                     if not any(s in p.name for s in (".linear-solves.", ".design."))]
            if paths:
                histories.append(paths[0])
        if len(histories) == 2:
            comparisons[stem] = compare_histories(*histories)
    (destination / "summary.json").write_text(
        json.dumps({"runs": runs, "comparisons": comparisons}, indent=2, sort_keys=True) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    archive(args.source, args.destination)


if __name__ == "__main__":
    main()
