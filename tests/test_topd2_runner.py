import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
from test_density_input import write_fixture


class CaseRunnerTests(unittest.TestCase):
    def test_runs_realization_after_successful_2d_cantilever_app(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            fixture = write_fixture(temporary / "fixture.vtu")
            case = json.loads((ROOT / "cases/minimal.json").read_text())
            case["name"] = "realizable-cantilever"
            case["mesh"].update({"nx": 2, "ny": 1, "width": 2.0, "height": 1.0})
            case["realization"] = {
                "enabled": True,
                "threshold": 0.75,
                "extrusion_thickness": 0.05,
                "units": "m",
                "attachments": [
                    {"name": "clamp-left", "kind": "support", "side": "left",
                     "start": 0, "end": 0},
                    {"name": "traction-right", "kind": "load", "side": "right",
                     "start": 0, "end": 0},
                ],
            }
            case_path = temporary / "realizable-case.json"
            case_path.write_text(json.dumps(case))
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, shutil, sys\n"
                "if '--solid-profile' in sys.argv:\n"
                "  profile = pathlib.Path(sys.argv[sys.argv.index('--solid-profile') + 1])\n"
                "  output = pathlib.Path(sys.argv[sys.argv.index('--solid-output') + 1])\n"
                "  output.write_text(json.dumps({'schema_version': 1, 'dofs': 24,"
                " 'retained_cells': 2, 'compliance': 1.0, 'maximum_displacement': 0.2,"
                " 'relative_free_residual': 1e-12,"
                " 'relative_vertical_force_imbalance': 1e-12}))\n"
                "else:\n"
                "  prefix = pathlib.Path(sys.argv[sys.argv.index('--output-prefix') + 1])\n"
                f"  shutil.copyfile({str(fixture)!r}, str(prefix) + '.vtu')\n"
            )
            executable.chmod(0o755)
            output_directory = temporary / "outputs"

            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )

            prefix = output_directory / case["name"]
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(Path(str(prefix) + ".profile.json").is_file())
            self.assertTrue(Path(str(prefix) + ".stl").is_file())
            self.assertTrue(Path(str(prefix) + ".realization.json").is_file())
            self.assertTrue(Path(str(prefix) + ".reanalysis.json").is_file())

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
                "change_tolerance": 0.01,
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
            self.assertEqual(resolved["--change-tolerance"], "0.01")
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
