"""Check optional heat design export without changing optimization."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    executable = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        case = ROOT / "cases/heat-local-sink-2d-realization.json"
        name = json.loads(case.read_text())["name"]
        for mode in ("final", "none"):
            output = root / mode
            subprocess.run([
                sys.executable, str(ROOT / "tools/topd2.py"), "run", str(case),
                "--executable", str(executable), "--output-dir", str(output),
                "--no-realization", "--density-output", "none",
                "--design-output", mode,
            ], check=True, capture_output=True, text=True)
        for suffix in (".design.csv", ".design.json"):
            if not (root / "final" / (name + suffix)).is_file():
                raise AssertionError(f"missing requested {suffix}")
            if (root / "none" / (name + suffix)).exists():
                raise AssertionError(f"unexpected {suffix}")
        if ((root / "final" / (name + ".csv")).read_bytes() !=
                (root / "none" / (name + ".csv")).read_bytes()):
            raise AssertionError("optimization histories differ")
        print("Heat design output is optional and histories match")


if __name__ == "__main__":
    main()
