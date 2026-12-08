import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class CaseRunnerTests(unittest.TestCase):
    def test_forwards_projected_filter_and_projection_settings(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads((ROOT / "cases/minimal.json").read_text())
            case["optimization"].update({
                "design_filter": "three_field_projected",
                "projection_threshold": 0.45,
                "projection_mode": "robust_three_field",
                "projection_threshold_offset": 0.08,
                "projection_beta": 1.0,
                "projection_beta_final": 8.0,
                "projection_beta_continuation_iterations": 20,
                "regularization_type": "phase_field",
                "regularization_weight": 0.2,
                "regularization_length_scale": 0.35,
            })
            case_path = temporary / "projected-case.json"
            case_path.write_text(json.dumps(case))
            recorded_arguments = temporary / "arguments.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                f"pathlib.Path({str(recorded_arguments)!r}).write_text(json.dumps(sys.argv[1:]))\n"
            )
            executable.chmod(0o755)
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            forwarded = json.loads(recorded_arguments.read_text())
            resolved = dict(zip(forwarded[::2], forwarded[1::2]))
            for option in (
                "--regularization-type",
                "--regularization-weight",
                "--regularization-length-scale",
            ):
                self.assertEqual(forwarded.count(option), 1)
            self.assertEqual(resolved["--design-filter"], "three_field_projected")
            self.assertEqual(resolved["--projection-threshold"], "0.45")
            self.assertEqual(resolved["--projection-mode"], "robust_three_field")
            self.assertEqual(resolved["--projection-threshold-offset"], "0.08")
            self.assertEqual(resolved["--projection-beta"], "1.0")
            self.assertEqual(resolved["--projection-beta-final"], "8.0")
            self.assertEqual(
                resolved["--projection-beta-continuation-iterations"], "20"
            )
            self.assertEqual(resolved["--regularization-type"], "phase_field")
            self.assertEqual(resolved["--regularization-weight"], "0.2")
            self.assertEqual(resolved["--regularization-length-scale"], "0.35")

    def test_forwards_mma_selection_to_the_application(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads((ROOT / "cases/minimal.json").read_text())
            case["optimizer"] = "MMA"
            case["optimization"]["design_filter"] = "one_field_sensitivity"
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
            self.assertEqual(forwarded_arguments[
                forwarded_arguments.index("--design-filter") + 1
            ], "one_field_sensitivity")


if __name__ == "__main__":
    unittest.main()
