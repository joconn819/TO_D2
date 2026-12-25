"""Check the active and relaxed transverse-bound results on the same grid."""
import argparse
import csv
import json
from pathlib import Path


def read_density(path):
    with path.open() as stream:
        return {(r["x"], r["y"], r["z"]): float(r["density"])
                for r in csv.DictReader(stream)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    directory = parser.parse_args().directory
    limited = json.loads((directory / "serial.json").read_text())
    relaxed = json.loads((directory / "relaxed.json").read_text())
    with (directory / "serial.response-constraints.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert rows and {r["load_case"] for r in rows} == {"downward", "transverse"}
    assert all(float(r["normalized_residual"]) <= 1e-7 for r in rows)
    assert limited["final_displacement"] <= 200.00002
    assert relaxed["final_displacement"] > 200.
    assert limited["final_ks_von_mises_stress"] <= 178.3361
    a = read_density(directory / "serial.density.csv")
    b = read_density(directory / "relaxed.density.csv")
    assert a.keys() == b.keys() and a
    gap = max(abs(a[k] - b[k]) for k in a)
    assert gap > 1e-4
    print(json.dumps({"limited_displacement": limited["final_displacement"],
                      "relaxed_displacement": relaxed["final_displacement"],
                      "maximum_density_difference": gap}, indent=2))


if __name__ == "__main__":
    main()
