"""Check adaptive selection and replay through the case runner."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    executable = str(Path(sys.argv[1]).resolve())
    case = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else ROOT / "cases/local-heat-adaptive.json"
    config = json.loads(case.read_text())
    name = config["name"]
    cells = config["mesh"]["nx"] * config["mesh"]["ny"] * config["mesh"].get("nz", 1)
    selected_count = (cells + (7 if "nz" in config["mesh"] else 3)) // (
        8 if "nz" in config["mesh"] else 4)
    command = [sys.executable, str(ROOT / "tools/topd2.py"), "run",
               str(case),
               "--executable", executable]
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        checkpoint = root / "checkpoint.json"

        def run(name, *extra):
            subprocess.run(command + ["--output-dir", str(root / name), *map(str, extra)],
                           check=True, stdout=subprocess.DEVNULL)

        run("full")
        run("partial", "--checkpoint-file", checkpoint, "--stop-after-iteration", 3)
        run("resumed", "--resume-from", checkpoint)
        for suffix in (".csv", ".design.csv", ".optimization.json", ".vtu"):
            assert (root/"full"/(name+suffix)).read_bytes() == (root/"resumed"/(name+suffix)).read_bytes()
        with (root/"full"/(name+".csv")).open() as stream:
            history = list(csv.DictReader(stream))
        schedule = config["analysis_refinement"]["schedule"]
        expected = [next(e["policy"] for e in reversed(schedule) if e["iteration"] <= i)
                    for i in range(config["optimization"]["iterations"]+1)]
        assert [r["policy"] for r in history] == expected
        for row in history:
            selected = json.loads(row["selected_parents"])
            assert len(selected) == (selected_count if row["policy"] in
                                     ("adaptive", "adaptive_hp", "adaptive_weighted", "adaptive_patch") else 0)
            assert len(set(selected)) == len(selected)
            assert all(0 <= p < cells for p in selected)
            assert float(row["free_residual"]) < 1e-8
            assert abs(float(row["volume"])-.4) < 1e-10


if __name__ == "__main__":
    main()
