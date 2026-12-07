import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class CaseRunnerTests(unittest.TestCase):
    def test_forwards_mma_selection_to_the_application(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads((ROOT / "cases/minimal.json").read_text())
            case["optimizer"] = "MMA"
            case_path = temporary / "mma-case.json"
            case_path.write_text(json.dumps(case))
            recorded_arguments = temporary / "arguments.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                f"pathlib.Path({str(recorded_arguments)!r}).write_text(json.dumps(sys.argv[1:]))\n"
            )
            executable.chmod(0o755)
            output_directory = temporary / "output"
            result = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools/topd2.py"),
                    "run",
                    str(case_path),
                    "--executable",
                    str(executable),
                    "--output-dir",
                    str(output_directory),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            forwarded_arguments = json.loads(recorded_arguments.read_text())
            self.assertEqual(forwarded_arguments[
                forwarded_arguments.index("--optimizer") + 1
            ], "MMA")


if __name__ == "__main__":
    unittest.main()
