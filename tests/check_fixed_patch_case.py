#!/usr/bin/env python3
"""Check explicit patch selections through case validation and checkpoint replay."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main(executable):
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        for physics in ("heat", "elasticity"):
            for dim in (2, 3):
                suffix = "-3d" if dim == 3 else ""
                config = json.loads((ROOT/f"cases/local-{physics}-adaptive-patch{suffix}.json").read_text())
                config["analysis_refinement"] = dict(
                    schedule=[dict(iteration=0, policy="adaptive_patch"),
                              dict(iteration=2, policy="fixed_patch")], fixed_parents=[0, 1])
                case = root/"case.json"
                case.write_text(json.dumps(config))
                command = [sys.executable, str(ROOT/"tools/topd2.py")]
                run = command + ["run", str(case), "--executable", executable]

                def invoke(folder, *args):
                    subprocess.run(run+["--output-dir", str(root/folder), *map(str, args)],
                                   check=True, stdout=subprocess.DEVNULL, timeout=180)

                invoke("full")
                checkpoint = root/"checkpoint.json"
                invoke("partial", "--checkpoint-file", checkpoint, "--stop-after-iteration", 3)
                invoke("resumed", "--resume-from", checkpoint)
                for extension in (".csv", ".design.csv", ".optimization.json", ".vtu"):
                    filename = config["name"]+extension
                    if (root/"full"/filename).read_bytes() != (root/"resumed"/filename).read_bytes():
                        raise ValueError("fixed patch replay differs")
                with (root/"full"/(config["name"]+".csv")).open() as stream:
                    rows = list(csv.DictReader(stream))
                for row in rows[2:]:
                    if row["policy"] != "fixed_patch" or json.loads(row["selected_parents"]) != [0, 1]:
                        raise ValueError("fixed patch selection not preserved")
                for invalid in ([], [0, 0], [-1], [10**9], [True]):
                    config["analysis_refinement"]["fixed_parents"] = invalid
                    case.write_text(json.dumps(config))
                    result = subprocess.run(command+["validate", str(case)], capture_output=True)
                    if result.returncode == 0:
                        raise ValueError(f"invalid selection accepted: {invalid}")


if __name__ == "__main__":
    main(str(Path(sys.argv[1]).resolve()))
