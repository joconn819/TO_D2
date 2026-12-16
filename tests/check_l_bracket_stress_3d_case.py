#!/usr/bin/env python3
"""Compare the 3D stress case runner against the native pilot."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    case = json.loads((root / "cases/l-bracket-3d-ks-stress-pilot.json").read_text())
    case["optimization"]["iterations"] = 2
    with tempfile.TemporaryDirectory() as directory:
        folder = Path(directory)
        case_path = folder / "case.json"
        case_path.write_text(json.dumps(case))
        command = [sys.executable, str(root / "tools/topd2.py"), "run",
                   str(case_path), "--executable", args.executable,
                   "--output-dir", str(folder)]
        result = json.loads(subprocess.check_output(command, text=True))
        assert result["stress_aggregation"] == "volume_normalized_log_mean_exp"
        native = folder / "native"
        limit = case["constraints"][0]
        direct = json.loads(subprocess.check_output([
            args.executable, "--l-bracket-stress-3d-pilot", str(native),
            "--nx", "20", "--nz", "2", "--iterations", "2",
            "--volume-fraction", "0.4", "--filter-radius", "0.075",
            "--move-limit", "0.02", "--stress-upper-bound", str(limit["upper_bound"]),
            "--stress-scale", str(limit["scale"]), "--ks-parameter", "2.0",
            "--stress-aggregation", limit["aggregation"],
        ], text=True))
        for key, value in direct.items():
            assert result[key] == value, key
        prefix = folder / case["name"]
        assert Path(str(prefix) + ".history.csv").read_bytes() == Path(
            str(native) + ".history.csv").read_bytes()
        assert Path(str(prefix) + ".density.csv").read_bytes() == Path(
            str(native) + ".density.csv").read_bytes()
        with Path(str(prefix) + ".density.csv").open() as stream:
            assert len(list(csv.DictReader(stream))) == 512
        Path(str(prefix) + ".density.csv").unlink()
        subprocess.check_output(command + ["--density-output", "none"], text=True)
        assert not Path(str(prefix) + ".density.csv").exists()


if __name__ == "__main__":
    main()
