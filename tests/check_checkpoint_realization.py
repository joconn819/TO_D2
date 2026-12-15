"""Verify a resumed checkpoint can export a solid without writing density."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    executable = Path(sys.argv[1]).resolve()
    case = json.loads((ROOT / "cases/restart-checkpoint-cantilever-2d.json").read_text())
    case["realization"] = {
        "enabled": True, "threshold": 0.2, "extrusion_thickness": 0.05,
        "units": "m", "attachments": [
            {"name": "clamp", "kind": "support", "side": "left", "start": 0, "end": 39},
            {"name": "load", "kind": "load", "side": "right", "start": 16, "end": 23},
        ],
    }
    with tempfile.TemporaryDirectory() as temporary:
        directory = Path(temporary)
        full = directory / "full.json"
        full.write_text(json.dumps(case))
        case["optimization"]["iterations"] = 10
        first = directory / "first.json"
        first.write_text(json.dumps(case))
        checkpoint = directory / "restart.bin"
        runner = [sys.executable, str(ROOT / "tools/topd2.py"), "run"]
        common = ["--executable", str(executable)]
        for source, name, extra in (
            (full, "off", []),
            (first, "first", ["--checkpoint-file", str(checkpoint), "--checkpoint-every", "5"]),
            (full, "resumed", ["--resume-from", str(checkpoint), "--density-output", "none"]),
        ):
            result = subprocess.run(
                [*runner, str(source), *common, "--output-dir", str(directory / name), *extra],
                text=True, capture_output=True)
            if result.returncode:
                raise RuntimeError(f"{name}: {result.stderr}\n{result.stdout}")
        name = case["name"]
        for suffix in (".csv", ".optimization.json", ".profile.json", ".stl",
                       ".realization.json", ".reanalysis.json"):
            a = directory / "off" / (name + suffix)
            b = directory / "resumed" / (name + suffix)
            if a.read_bytes() != b.read_bytes():
                raise AssertionError(f"resumed {suffix} differs")
        if (directory / "resumed" / (name + ".vtu")).exists():
            raise AssertionError("resumed run wrote a density VTU")
        print("Resumed checkpoint and in-memory solid export match")


if __name__ == "__main__":
    main()
