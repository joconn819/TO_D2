"""Unit tests for the scale manifest contract and artifact parsers."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from scale_runner import (  # noqa: E402
    ACCEPTANCE_TIERS,
    ScaleManifestError,
    collect_manifest,
    create_manifest,
    execute_fixed_design_run,
    execute_scale_run,
    parse_application_timing,
    parse_gnu_time,
    parse_history,
    parse_linear_solve_history,
)


class ScaleRunnerTests(unittest.TestCase):
    def test_line_search_iteration_limit_can_have_small_change(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            manifest = create_manifest(ROOT/"cases/elasticity-two-field-simp-spectral-search-80x40.json",
                                       "kkt-stop", "routine")
            manifest["case"]["settings"]["optimization"]["iterations"] = 1
            history = root/"history.csv"
            history.write_text("iteration,compliance,volume_fraction,max_design_change\n"
                               "0,10,0.4,0\n1,2,0.4,0.001\n")
            summary = root/"summary.json"
            data = dict(schema_version=1, physics="elasticity", iterations=1,
                        final_objective=2, volume_fraction=.4, stop_reason="iteration_limit")
            summary.write_text(json.dumps(data))
            collect_manifest(manifest, history_path=history, optimization_summary_path=summary)
            data["stop_reason"] = "change_tolerance"
            summary.write_text(json.dumps(data))
            collect_manifest(manifest, history_path=history, optimization_summary_path=summary)
            history.write_text("iteration,compliance,volume_fraction,max_design_change\n"
                               "0,10,0.4,0\n1,2,0.4,0.1\n")
            with self.assertRaisesRegex(ScaleManifestError, "stop reason"):
                collect_manifest(manifest, history_path=history, optimization_summary_path=summary)

    def test_oc_line_search_solve_phases(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"solves.csv"
            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_compliance,12,1e-10\n"
                "1,1,oc_line_search_candidate,state_for_compliance,12,1e-10\n"
                "2,1,line_search_restore,state_for_compliance,12,1e-10\n")
            rows = parse_linear_solve_history(path)
            self.assertEqual([r["phase"] for r in rows],
                             ["initial_design", "oc_line_search_candidate", "line_search_restore"])

    def test_eso_stop_checks_first_target_and_removal_count(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            case = ROOT / "cases/eso-cantilever-2d-32-update.json"
            history = root / "history.csv"
            summary = root / "summary.json"
            for steps, invalid_change in ((30, False), (30, True), (29, False), (31, False)):
                manifest = create_manifest(case, "eso-stop", "routine")
                rows = ["iteration,compliance,volume_fraction,max_design_change"]
                for i in range(steps + 1):
                    change = 0 if i == 0 or i > 30 or (invalid_change and i == 2) else .02
                    rows.append(f"{i},2,{max(.4, 1-i*.02)},{change}")
                history.write_text("\n".join(rows)+"\n")
                summary.write_text(json.dumps(dict(schema_version=1, physics="elasticity",
                    iterations=steps, final_objective=2, volume_fraction=max(.4, 1-steps*.02),
                    stop_reason="eso_target_volume")))
                paths = dict(history_path=history, optimization_summary_path=summary)
                if steps == 30 and not invalid_change:
                    out = collect_manifest(manifest, **paths)
                    self.assertEqual(out["measurements"]["outer_iterations"], 30)
                else:
                    with self.assertRaisesRegex(ScaleManifestError, "ESO"):
                        collect_manifest(manifest, **paths)

    def test_collect_verifies_restored_beso_design(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            manifest = create_manifest(ROOT / "cases/beso-connected-cantilever-2d.json",
                                       "restored-beso", "routine")
            history = root / "history.csv"
            history.write_text(
                "iteration,compliance,volume_fraction,max_design_change\n"
                "0,10,1,0\n1,2,0.4,0.1\n2,3,0.4,0.1\n")
            summary = root / "summary.json"
            data = {"schema_version": 1, "physics": "elasticity", "iterations": 2,
                    "stop_reason": "iteration_limit", "final_objective": 2,
                    "volume_fraction": 0.4, "best_design_restored": True,
                    "best_design_iteration": 1}
            summary.write_text(json.dumps(data))
            solves = root / "solves.csv"
            solves.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_compliance,12,1e-10\n"
                "1,1,updated_design,state_for_compliance,12,1e-10\n"
                "2,2,updated_design,state_for_compliance,12,1e-10\n"
                "3,2,best_beso_design_reanalysis,state_for_compliance,12,1e-10\n")
            collected = collect_manifest(manifest, history_path=history,
                                         linear_solve_path=solves,
                                         optimization_summary_path=summary)
            self.assertEqual(collected["measurements"]["final_objective"], 2)
            self.assertEqual(collected["measurements"]["last_history_objective"], 3)
            self.assertEqual(collected["measurements"]["best_design_iteration"], 1)
            data["best_design_iteration"] = 2
            summary.write_text(json.dumps(data))
            with self.assertRaisesRegex(ScaleManifestError, "objective does not match"):
                collect_manifest(manifest, history_path=history,
                                 optimization_summary_path=summary)
            data["best_design_iteration"] = 3
            summary.write_text(json.dumps(data))
            with self.assertRaisesRegex(ScaleManifestError, "invalid restored"):
                collect_manifest(manifest, history_path=history,
                                 optimization_summary_path=summary)
            with self.assertRaisesRegex(ScaleManifestError, "lacks a matching summary"):
                collect_manifest(manifest, history_path=history, linear_solve_path=solves)

    def test_manifest_records_polynomial_degree_and_estimated_dofs(self):
        manifest = create_manifest(
            ROOT / "cases/heat-q2-assembled-2d.json",
            "q2-manifest-001",
            "routine",
        )
        self.assertEqual(manifest["case"]["discretization"], {
            "polynomial_degree": 2,
            "estimated_unconstrained_dofs": 221,
        })
        elasticity_manifest = create_manifest(
            ROOT / "cases/elasticity-q2-assembled-2d.json",
            "q2-elasticity-manifest-001",
            "routine",
        )
        self.assertEqual(
            elasticity_manifest["case"]["discretization"]["estimated_unconstrained_dofs"],
            306,
        )
        on_the_fly_manifest = create_manifest(
            ROOT / "cases/test-filter-storage-elasticity-2d.json",
            "on-the-fly-manifest-001", "routine",
        )
        self.assertEqual(on_the_fly_manifest["case"]["filter"]["storage"],
                         "on_the_fly")
        mbb_manifest = create_manifest(
            ROOT / "cases/elasticity-q2-mbb-assembled-2d.json",
            "q2-mbb-manifest-001",
            "routine",
        )
        self.assertEqual(
            mbb_manifest["case"]["discretization"]["estimated_unconstrained_dofs"],
            306,
        )
        heat_3d_manifest = create_manifest(
            ROOT / "cases/heat-q2-assembled-3d.json",
            "q2-heat-3d-manifest-001",
            "routine",
        )
        self.assertEqual(
            heat_3d_manifest["case"]["discretization"]["estimated_unconstrained_dofs"],
            315,
        )
        elasticity_3d_manifest = create_manifest(
            ROOT / "cases/elasticity-q2-assembled-3d.json",
            "q2-elasticity-3d-manifest-001",
            "routine",
        )
        self.assertEqual(
            elasticity_3d_manifest["case"]["discretization"]["estimated_unconstrained_dofs"],
            945,
        )
        elasticity_3d_scale_manifest = create_manifest(
            ROOT / "cases/elasticity-q2-assembled-3d-8x6x4.json",
            "q2-elasticity-3d-scale-manifest-001",
            "routine",
        )
        self.assertEqual(
            elasticity_3d_scale_manifest["case"]["discretization"]["estimated_unconstrained_dofs"],
            5967,
        )

    def test_manifest_captures_compiler_dependencies_and_build_mode(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            build = temporary / "build"
            app = build / "bin" / "topd2"
            app.parent.mkdir(parents=True)
            app.write_text("fake executable", encoding="utf-8")
            compiler = temporary / "fake-cxx"
            compiler.write_text(
                "#!/bin/sh\nprintf '%s\\n' 'Example C++ compiler 12.3.4'\n",
                encoding="utf-8",
            )
            compiler.chmod(0o755)
            compiler_metadata = build / "CMakeFiles" / "3.29.0" / "CMakeCXXCompiler.cmake"
            compiler_metadata.parent.mkdir(parents=True)
            compiler_metadata.write_text(
                'set(CMAKE_CXX_COMPILER_ID "GNU")\n'
                'set(CMAKE_CXX_COMPILER_VERSION "12.3.4")\n',
                encoding="utf-8",
            )
            dealii_prefix = temporary / "dealii-install"
            dealii_dir = dealii_prefix / "lib" / "cmake" / "deal.II"
            kokkos_dir = temporary / "deps" / "Kokkos"
            dealii_dir.mkdir(parents=True)
            kokkos_dir.mkdir(parents=True)
            dealii_header = (
                dealii_prefix / "include" / "deal.II" / "base" / "config.h"
            )
            dealii_header.parent.mkdir(parents=True)
            dealii_header.write_text(
                '#define DEAL_II_PACKAGE_VERSION "9.9.0-pre"\n',
                encoding="utf-8",
            )
            (dealii_dir / "deal.IIConfigVersion.cmake").write_text(
                'set(PACKAGE_VERSION "9.9.0")\n', encoding="utf-8"
            )
            (kokkos_dir / "KokkosConfigVersion.cmake").write_text(
                'set(PACKAGE_VERSION "5.3.1")\n', encoding="utf-8"
            )
            (build / "CMakeCache.txt").write_text(
                "CMAKE_CXX_COMPILER:FILEPATH=" + str(compiler) + "\n"
                "CMAKE_BUILD_TYPE:STRING=RelWithDebInfo\n"
                "CMAKE_GENERATOR:INTERNAL=Unix Makefiles\n"
                "CMAKE_HOME_DIRECTORY:INTERNAL=" + str(ROOT) + "\n"
                "deal.II_DIR:PATH=" + str(dealii_dir) + "\n"
                "Kokkos_DIR:PATH=" + str(kokkos_dir) + "\n",
                encoding="utf-8",
            )

            manifest = create_manifest(
                ROOT / "cases/minimal.json",
                "build-metadata-001",
                "routine",
                application_executable=app,
            )

        environment = manifest["environment"]
        self.assertEqual(environment["compiler"]["path"], str(compiler.resolve()))
        self.assertEqual(environment["compiler"]["id"], "GNU")
        self.assertEqual(environment["compiler"]["version"], "12.3.4")
        self.assertEqual(environment["dependency_versions"], {
            "deal.II": "9.9.0-pre",
            "Kokkos": "5.3.1",
        })
        self.assertEqual(environment["build_mode"], "RelWithDebInfo")
        self.assertEqual(environment["build_generator"], "Unix Makefiles")
        self.assertNotIn("compiler", manifest["unavailable_metrics"])
        self.assertNotIn("dependency_versions", manifest["unavailable_metrics"])
        self.assertNotIn("build_mode", manifest["unavailable_metrics"])
        self.assertNotIn("build_generator", manifest["unavailable_metrics"])

    def test_manifest_ignores_cmake_cache_for_another_source_tree(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            build = temporary / "unrelated-build"
            app = build / "topd2"
            app.parent.mkdir(parents=True)
            app.write_text("unrelated executable", encoding="utf-8")
            (build / "CMakeCache.txt").write_text(
                "CMAKE_HOME_DIRECTORY:INTERNAL=/tmp/another-project\n"
                "CMAKE_CXX_COMPILER:FILEPATH=/usr/bin/c++\n"
                "CMAKE_BUILD_TYPE:STRING=Release\n",
                encoding="utf-8",
            )
            manifest = create_manifest(
                ROOT / "cases/minimal.json",
                "unrelated-build-001",
                "routine",
                application_executable=app,
            )

        self.assertIsNone(manifest["environment"]["compiler"])
        self.assertIsNone(manifest["environment"]["build_mode"])
        self.assertIsNone(manifest["environment"]["build_metadata_source"])
        self.assertIn("compiler", manifest["unavailable_metrics"])
        self.assertIn("build_mode", manifest["unavailable_metrics"])

    def test_failed_compiler_version_query_is_not_recorded_as_a_version(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            build = temporary / "build"
            app = build / "topd2"
            app.parent.mkdir(parents=True)
            app.write_text("fake executable", encoding="utf-8")
            compiler = temporary / "broken-wrapper"
            compiler.write_text(
                "#!/bin/sh\necho 'nvcc: command not found' >&2\nexit 127\n",
                encoding="utf-8",
            )
            compiler.chmod(0o755)
            (build / "CMakeCache.txt").write_text(
                "CMAKE_HOME_DIRECTORY:INTERNAL=" + str(ROOT) + "\n"
                "CMAKE_CXX_COMPILER:FILEPATH=" + str(compiler) + "\n",
                encoding="utf-8",
            )
            manifest = create_manifest(
                ROOT / "cases/minimal.json",
                "failed-version-query-001",
                "routine",
                application_executable=app,
            )

        self.assertIsNone(manifest["environment"]["compiler"]["version"])
        self.assertIsNone(manifest["environment"]["compiler"]["version_source"])
        self.assertIn("compiler", manifest["unavailable_metrics"])

    def test_application_timing_parser_preserves_honest_phase_scopes(self):
        payload = {
            "schema_version": 1,
            "seconds": {
                "application_initialization": 0.12,
                "optimization_call": 8.5,
                "optimization_loop": 7.75,
                "output_files": 0.08,
            },
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "timing.json"
            path.write_text(json.dumps(payload), encoding="utf-8")
            values = parse_application_timing(path)

        self.assertEqual(values["application_initialization_seconds"], 0.12)
        self.assertEqual(values["optimization_call_seconds"], 8.5)
        self.assertEqual(values["optimization_loop_seconds"], 7.75)
        self.assertEqual(values["optimization_nonloop_seconds"], 0.75)
        self.assertEqual(values["output_seconds"], 0.08)

    def test_application_timing_parser_rejects_loop_longer_than_optimizer_call(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "timing.json"
            path.write_text(json.dumps({
                "schema_version": 1,
                "seconds": {
                    "application_initialization": 0.1,
                    "optimization_call": 1.0,
                    "optimization_loop": 2.0,
                    "output_files": 0.1,
                },
            }), encoding="utf-8")
            with self.assertRaisesRegex(ScaleManifestError, "exceeds optimizer call"):
                parse_application_timing(path)

    def test_application_timing_parser_accepts_nested_schema_v2_phases(self):
        payload = {
            "schema_version": 2,
            "seconds": {
                "application_initialization": 0.12,
                "optimization_call": 8.5,
                "optimization_loop": 7.75,
                "output_files": 0.08,
                "model_setup": 0.25,
                "projection_volume_correction": 0.04,
                "gradient_evaluation": 8.0,
                "optimizer_update": 0.6,
            },
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "timing.json"
            path.write_text(json.dumps(payload), encoding="utf-8")
            values = parse_application_timing(path)

        self.assertEqual(values["model_setup_seconds"], 0.25)
        self.assertEqual(values["projection_volume_correction_seconds"], 0.04)
        self.assertEqual(values["gradient_evaluation_seconds"], 8.0)
        self.assertEqual(values["optimizer_update_seconds"], 0.6)

    def test_application_timing_parser_rejects_invalid_nested_schema_v2_phases(self):
        base = {
            "application_initialization": 0.12,
            "optimization_call": 8.5,
            "optimization_loop": 7.75,
            "output_files": 0.08,
            "model_setup": 0.25,
            "projection_volume_correction": 0.04,
            "gradient_evaluation": 8.0,
            "optimizer_update": 0.6,
        }
        invalid = [
            ("model_setup", 0.76, "model setup time exceeds optimization nonloop"),
            ("projection_volume_correction", 8.6, "projection volume correction time exceeds optimizer call"),
            ("gradient_evaluation", 8.6, "gradient evaluation time exceeds optimizer call"),
            ("optimizer_update", 7.8, "optimizer update time exceeds optimization loop"),
            ("optimizer_update", True, "optimizer_update must be finite and non-negative"),
            ("gradient_evaluation", float("nan"), "gradient_evaluation must be finite and non-negative"),
            ("projection_volume_correction", -0.1, "projection_volume_correction must be finite and non-negative"),
        ]
        for key, value, error in invalid:
            with self.subTest(key=key, value=value):
                payload = {"schema_version": 2, "seconds": {**base, key: value}}
                with tempfile.TemporaryDirectory() as directory:
                    path = Path(directory) / "timing.json"
                    path.write_text(json.dumps(payload), encoding="utf-8")
                    with self.assertRaisesRegex(ScaleManifestError, error):
                        parse_application_timing(path)

    def test_public_fixed_design_command_writes_profile_reanalysis_manifest(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            profile = temporary / "solid.profile.json"
            profile.write_text(json.dumps({"format": "TO_D2_PLANAR_PROFILE"}))
            fake_app = temporary / "fake-topd2"
            fake_app.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                "output = pathlib.Path(sys.argv[sys.argv.index('--solid-output') + 1])\n"
                "output.write_text(json.dumps({'dofs': 30, 'retained_cells': 12,"
                " 'compliance': 4.5, 'maximum_displacement': 0.25,"
                " 'relative_free_residual': 1e-10,"
                " 'relative_vertical_force_imbalance': 1e-11}))\n"
            )
            fake_app.chmod(0o755)
            fake_time = temporary / "fake-time"
            fake_time.write_text(
                "#!/usr/bin/env python3\n"
                "import pathlib, subprocess, sys\n"
                "pathlib.Path(sys.argv[3]).write_text("
                "'Elapsed (wall clock) time (h:mm:ss or m:ss): 0:00.30\\n'"
                "+ 'Maximum resident set size (kbytes): 128\\n')\n"
                "raise SystemExit(subprocess.run(sys.argv[4:]).returncode)\n"
            )
            fake_time.chmod(0o755)
            manifest_path = temporary / "manifest.json"
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/scale_runner.py"), "fixed-design",
                 str(ROOT / "cases/minimal.json"), str(profile),
                 "--executable", str(fake_app), "--run-id", "fixed-cli-01",
                 "--tier", "reference", "--output-dir", str(temporary / "runs"),
                 "--gnu-time", str(fake_time), "--manifest-output", str(manifest_path)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

        self.assertEqual(manifest["status"], "fixed_design_completed")
        self.assertEqual(manifest["execution"]["stage"], "fixed_design_solve")
        self.assertEqual(manifest["measurements"]["fixed_design_process_seconds"], 0.3)
        self.assertEqual(manifest["measurements"]["peak_host_rss_bytes"], 128 * 1024)
        self.assertEqual(manifest["measurements"]["fixed_design"]["compliance"], 4.5)
        self.assertIsNone(manifest["measurements"]["fixed_design_solve_seconds"])

    def test_fixed_design_command_records_solid_reanalysis_metrics(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            profile = temporary / "solid.profile.json"
            profile.write_text(json.dumps({"format": "TO_D2_PLANAR_PROFILE"}))
            fake_app = temporary / "fake-topd2"
            fake_app.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                "output = pathlib.Path(sys.argv[sys.argv.index('--solid-output') + 1])\n"
                "output.write_text(json.dumps({'dofs': 30, 'retained_cells': 12,"
                " 'compliance': 4.5, 'maximum_displacement': 0.25,"
                " 'relative_free_residual': 1e-10,"
                " 'relative_vertical_force_imbalance': 1e-11}))\n"
            )
            fake_app.chmod(0o755)
            fake_time = temporary / "fake-time"
            fake_time.write_text(
                "#!/usr/bin/env python3\n"
                "import pathlib, subprocess, sys\n"
                "pathlib.Path(sys.argv[3]).write_text("
                "'Elapsed (wall clock) time (h:mm:ss or m:ss): 0:00.30\\n'"
                "+ 'Maximum resident set size (kbytes): 128\\n')\n"
                "raise SystemExit(subprocess.run(sys.argv[4:]).returncode)\n"
            )
            fake_time.chmod(0o755)

            manifest = execute_fixed_design_run(
                ROOT / "cases/minimal.json", profile, fake_app,
                "fixed-reference-01", "reference", temporary / "fixed-runs",
                gnu_time=fake_time,
            )

        self.assertEqual(manifest["status"], "fixed_design_completed")
        self.assertEqual(manifest["execution"]["stage"], "fixed_design_solve")
        self.assertEqual(manifest["measurements"]["fixed_design_process_seconds"], 0.3)
        self.assertEqual(manifest["measurements"]["peak_host_rss_bytes"], 128 * 1024)
        self.assertEqual(manifest["measurements"]["degrees_of_freedom"], 30)
        self.assertEqual(manifest["measurements"]["fixed_design"]["retained_cells"], 12)
        self.assertRegex(manifest["fixed_design_input"]["profile_sha256"], r"^[a-f0-9]{64}$")
        self.assertEqual(manifest["measurements"]["elapsed_wall_seconds"], 0.3)
        self.assertIsNone(manifest["measurements"]["setup_seconds"])
        self.assertIsNone(manifest["measurements"]["fixed_design_solve_seconds"])
        self.assertIn("setup_seconds", manifest["unavailable_metrics"])
        self.assertIn("fixed_design_solve_seconds", manifest["unavailable_metrics"])

    def test_public_run_command_writes_isolated_manifest_and_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            fake_app = temporary / "fake-topd2"
            fake_app.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                "prefix = pathlib.Path(sys.argv[sys.argv.index('--output-prefix') + 1])\n"
                "density_output = sys.argv[sys.argv.index('--density-output') + 1]\n"
                "pathlib.Path(str(prefix) + '.csv').write_text("
                "'iteration,compliance,volume_fraction,max_design_change,'"
                "+ 'material_interpolation,material_parameter,projection_beta,gray_fraction\\n'"
                "+ '0,10,0.4,0,SIMP,3,0,0.5\\n')\n"
                "pathlib.Path(str(prefix) + '.linear-solves.csv').write_text("
                "'evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\\n'"
                "+ '0,0,initial_design,state_for_compliance,12,1e-10\\n')\n"
                "pathlib.Path(str(prefix) + '.optimization.json').write_text(json.dumps({"
                "'schema_version': 1, 'physics': 'elasticity', 'initial_objective': 10.0,"
                "'final_objective': 10.0, 'volume_fraction': 0.4, 'iterations': 0,"
                "'stop_reason': 'iteration_limit'}))\n"
                "if density_output == 'final':\n"
                "    pathlib.Path(str(prefix) + '.vtu').write_text('<VTKFile/>')\n"
            )
            fake_app.chmod(0o755)
            fake_time = temporary / "fake-time"
            fake_time.write_text(
                "#!/usr/bin/env python3\n"
                "import pathlib, subprocess, sys\n"
                "pathlib.Path(sys.argv[3]).write_text("
                "'Elapsed (wall clock) time (h:mm:ss or m:ss): 0:00.10\\n'"
                "+ 'Maximum resident set size (kbytes): 16\\n')\n"
                "raise SystemExit(subprocess.run(sys.argv[4:]).returncode)\n"
            )
            fake_time.chmod(0o755)
            manifest_path = temporary / "manifest.json"
            run_root = temporary / "runs"
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/scale_runner.py"), "run",
                 str(ROOT / "cases/minimal.json"), "--executable", str(fake_app),
                 "--run-id", "cli-run-01", "--tier", "reference",
                 "--output-dir", str(run_root), "--output-cadence", "optimization_only",
                 "--gnu-time", str(fake_time), "--manifest-output", str(manifest_path)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            case_output = run_root / "cli-run-01" / "minimal-elasticity"
            self.assertTrue(Path(str(case_output) + ".csv").is_file())
            self.assertFalse(Path(str(case_output) + ".vtu").exists())
            resolved_case = json.loads(
                Path(str(case_output) + ".resolved.json").read_text(encoding="utf-8")
            )
            self.assertEqual(resolved_case["outputs"]["density_field"], "none")
            self.assertTrue(manifest["protocol"]["optimization_only_skips_density_field"])
            self.assertTrue(manifest["protocol"]["optimization_only_skips_realization"])
            self.assertEqual(manifest["protocol"]["current_cli_output"]["optimization_history"],
                             "each_outer_iteration")
            self.assertFalse(manifest["protocol"]["stage_capabilities"]["output"]
                             ["per_iteration_density_control"])
            self.assertEqual(manifest["status"], "completed")
            self.assertEqual(manifest["run_id"], "cli-run-01")

    def test_manifest_accepts_fixed_density_reference_stop_reason(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            manifest = create_manifest(
                ROOT / "cases/fixed-density-heat-direct.json",
                "fixed-reference-run", "reference",
            )
            resolved = temporary / "resolved.json"
            resolved.write_text(json.dumps({"name": manifest["case"]["name"]}))
            history = temporary / "history.csv"
            history.write_text(
                "iteration,objective,volume_fraction,max_design_change,"
                "material_interpolation,material_parameter,projection_beta,gray_fraction\n"
                "0,8.9,0.4,0,SIMP,3,0,0.5\n",
                encoding="utf-8",
            )
            solves = temporary / "linear-solves.csv"
            solves.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_response,32,1e-10\n",
                encoding="utf-8",
            )
            summary = temporary / "summary.json"
            summary.write_text(json.dumps({
                "schema_version": 1, "physics": "heat",
                "initial_objective": 8.9, "final_objective": 8.9,
                "volume_fraction": 0.4, "iterations": 0,
                "stop_reason": "fixed_density_reference",
            }), encoding="utf-8")
            manifest["protocol"]["execution_mode"] = "fixed_density_reference_cli"
            manifest = collect_manifest(
                manifest, resolved_path=resolved, history_path=history,
                linear_solve_path=solves, optimization_summary_path=summary,
            )

        self.assertEqual(manifest["measurements"]["outer_iterations"], 0)
        self.assertEqual(manifest["measurements"]["stop_reason"],
                         "fixed_density_reference")
        self.assertEqual(manifest["status"], "collected")

    def test_execute_wraps_app_without_launching_a_real_solver(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            fake_app = temporary / "fake-topd2"
            fake_app.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                "prefix = pathlib.Path(sys.argv[sys.argv.index('--output-prefix') + 1])\n"
                "density_output = sys.argv[sys.argv.index('--density-output') + 1]\n"
                "pathlib.Path(str(prefix) + '.csv').write_text("
                "'iteration,compliance,volume_fraction,max_design_change,'"
                "+ 'material_interpolation,material_parameter,projection_beta,gray_fraction\\n'"
                "+ '0,10,0.4,0,SIMP,3,0,0.5\\n1,8,0.4,0.1,SIMP,3,0,0.4\\n')\n"
                "pathlib.Path(str(prefix) + '.linear-solves.csv').write_text("
                "'evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\\n'"
                "+ '0,0,initial_design,state_for_compliance,12,1e-10\\n'"
                "+ '1,1,updated_design,state_for_compliance,14,2e-10\\n')\n"
                "if density_output == 'final':\n"
                "    pathlib.Path(str(prefix) + '.vtu').write_text('<VTKFile/>')\n"
                "pathlib.Path(str(prefix) + '.timing.json').write_text(json.dumps({"
                "'schema_version': 2, 'seconds': {'application_initialization': 0.12,"
                "'optimization_call': 8.5, 'optimization_loop': 7.75, 'output_files': 0.08,"
                "'model_setup': 0.25, 'projection_volume_correction': 0.04,"
                "'gradient_evaluation': 8.0, 'optimizer_update': 0.6}}))\n"
                "pathlib.Path(str(prefix) + '.optimization.json').write_text(json.dumps({"
                "'schema_version': 1, 'physics': 'elasticity', 'initial_objective': 10.0,"
                "'final_objective': 8.0, 'volume_fraction': 0.4, 'iterations': 1,"
                "'stop_reason': 'iteration_limit'}))\n"
            )
            fake_app.chmod(0o755)
            fake_time = temporary / "fake-time"
            fake_time.write_text(
                "#!/usr/bin/env python3\n"
                "import pathlib, subprocess, sys\n"
                "pathlib.Path(sys.argv[3]).write_text("
                "'Elapsed (wall clock) time (h:mm:ss or m:ss): 0:00.50\\n'"
                "+ 'Maximum resident set size (kbytes): 2048\\n')\n"
                "raise SystemExit(subprocess.run(sys.argv[4:]).returncode)\n"
            )
            fake_time.chmod(0o755)

            manifest = execute_scale_run(
                ROOT / "cases/minimal.json",
                fake_app,
                "fake-reference-run",
                "reference",
                temporary / "run-output",
                output_cadence="optimization_only",
                gnu_time=fake_time,
            )
            with self.assertRaisesRegex(ScaleManifestError, "already exists"):
                execute_scale_run(
                    ROOT / "cases/minimal.json",
                    fake_app,
                    "fake-reference-run",
                    "reference",
                    temporary / "run-output",
                    output_cadence="optimization_only",
                    gnu_time=fake_time,
                )

            self.assertEqual(manifest["status"], "completed")
            self.assertEqual(manifest["execution"]["exit_code"], 0)
            self.assertRegex(manifest["execution"]["application_sha256"], r"^[a-f0-9]{64}$")
            self.assertIn("working_tree_dirty", manifest["source"])
            self.assertIn("logical_cpu_count", manifest["environment"])
            self.assertEqual(manifest["measurements"]["outer_iterations"], 1)
            self.assertEqual(manifest["measurements"]["stop_reason"], "iteration_limit")
            self.assertEqual(manifest["measurements"]["elapsed_wall_seconds"], 0.5)
            self.assertEqual(manifest["measurements"]["optimization_loop_seconds"], 7.75)
            self.assertEqual(manifest["measurements"]["optimization_nonloop_seconds"], 0.75)
            self.assertEqual(manifest["measurements"]["application_initialization_seconds"], 0.12)
            self.assertEqual(manifest["measurements"]["model_setup_seconds"], 0.25)
            self.assertEqual(manifest["measurements"]["projection_volume_correction_seconds"], 0.04)
            self.assertEqual(manifest["measurements"]["gradient_evaluation_seconds"], 8.0)
            self.assertEqual(manifest["measurements"]["optimizer_update_seconds"], 0.6)
            self.assertEqual(manifest["measurements"]["output_seconds"], 0.08)
            self.assertEqual(manifest["measurements"]["peak_host_rss_bytes"], 2 * 1024 * 1024)
            self.assertEqual(
                manifest["measurements"]["state_and_adjoint_iterations"][
                    "state_for_compliance"]["maximum"], 14
            )
            self.assertEqual(
                manifest["measurements"]["true_linear_residuals"][
                    "state_for_compliance"]["maximum"], 2e-10
            )
            for artifact_name in ("resolved_case", "optimization_history", "gnu_time_report",
                                  "application_timing", "optimization_summary",
                                  "linear_solve_history"):
                self.assertGreater(manifest["measurements"]["artifact_bytes"][artifact_name], 0)
            self.assertTrue(manifest["protocol"]["optimization_only_skips_realization"])
            self.assertTrue(manifest["protocol"]["optimization_only_skips_density_field"])
            self.assertIsNone(manifest["measurements"]["fixed_design_solve_seconds"])
            self.assertFalse((temporary / "run-output" / "fake-reference-run" /
                              "minimal-elasticity.vtu").exists())

            normal_manifest = execute_scale_run(
                ROOT / "cases/minimal.json",
                fake_app,
                "fake-normal-run",
                "reference",
                temporary / "normal-output",
                output_cadence="normal",
                gnu_time=fake_time,
            )
            normal_prefix = temporary / "normal-output" / "fake-normal-run" / "minimal-elasticity"
            self.assertTrue(Path(str(normal_prefix) + ".vtu").is_file())
            normal_resolved = json.loads(
                Path(str(normal_prefix) + ".resolved.json").read_text(encoding="utf-8")
            )
            self.assertEqual(normal_resolved["outputs"]["density_field"], "final")
            self.assertFalse(normal_manifest["protocol"]["optimization_only_skips_density_field"])

    def test_gnu_time_parser_reads_elapsed_and_peak_rss(self):
        result = parse_gnu_time(
            "Elapsed (wall clock) time (h:mm:ss or m:ss): 1:02:03.25\n"
            "Maximum resident set size (kbytes): 4096\n"
        )
        self.assertEqual(result["elapsed_wall_seconds"], 3723.25)
        self.assertEqual(result["peak_host_rss_bytes"], 4 * 1024 * 1024)

    def test_gnu_time_parser_accepts_partial_metrics(self):
        result = parse_gnu_time("Maximum resident set size (kbytes): 12\n")
        self.assertIsNone(result["elapsed_wall_seconds"])
        self.assertEqual(result["peak_host_rss_bytes"], 12 * 1024)

    def test_collection_keeps_unreported_timing_metric_unavailable(self):
        with tempfile.TemporaryDirectory() as directory:
            time_path = Path(directory) / "time.txt"
            time_path.write_text("Maximum resident set size (kbytes): 12\n")
            manifest = create_manifest(
                ROOT / "cases/elasticity-cantilever-16x16x32.json",
                "partial-time-001", "reference",
            )
            collected = collect_manifest(manifest, time_path=time_path)
        self.assertEqual(collected["measurements"]["peak_host_rss_bytes"], 12 * 1024)
        self.assertIn("elapsed_wall_seconds", collected["unavailable_metrics"])

    def test_history_parser_reads_outer_responses_without_inner_solver_claims(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "history.csv"
            path.write_text(
                "iteration,compliance,volume_fraction,max_design_change,"
                "material_interpolation,material_parameter,projection_beta,gray_fraction\n"
                "0,10.0,0.4,0.0,SIMP,3.0,0.0,0.5\n"
                "1,8.0,0.4,0.1,SIMP,3.0,0.0,0.4\n",
                encoding="utf-8",
            )
            rows = parse_history(path, "elasticity")
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[-1]["iteration"], 1)
        self.assertEqual(rows[-1]["objective"], 8.0)

    def test_history_parser_rejects_noncontiguous_iterations(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "history.csv"
            path.write_text(
                "iteration,objective,volume_fraction,max_design_change\n"
                "0,1,0.4,0\n2,0.5,0.4,0.1\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ScaleManifestError, "contiguous"):
                parse_history(path, "heat")

    def test_linear_solve_history_parser_reads_evaluations_and_residuals(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "linear-solves.csv"
            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_compliance,12,1e-10\n"
                "1,1,updated_design,state_for_compliance,14,2e-10\n",
                encoding="utf-8",
            )
            rows = parse_linear_solve_history(path)
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[1]["optimization_iteration"], 1)
        self.assertEqual(rows[1]["iterations"], 14)
        self.assertEqual(rows[1]["relative_true_residual"], 2e-10)
        self.assertIsNone(rows[1]["preconditioner_setup_seconds"])

    def test_linear_solve_history_parser_reads_preconditioner_timings(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "linear-solves.csv"
            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,"
                "relative_true_residual,preconditioner_setup_seconds,"
                "preconditioner_apply_seconds\n"
                "0,0,initial_design,state_for_compliance,12,1e-10,0.25,0.5\n"
                "1,1,updated_design,state_for_compliance,14,2e-10,0,0.75\n",
                encoding="utf-8",
            )
            rows = parse_linear_solve_history(path)
        self.assertEqual(rows[0]["preconditioner_setup_seconds"], 0.25)
        self.assertEqual(rows[1]["preconditioner_apply_seconds"], 0.75)

    def test_linear_solve_history_rejects_negative_preconditioner_timing(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "linear-solves.csv"
            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,"
                "relative_true_residual,preconditioner_setup_seconds,"
                "preconditioner_apply_seconds\n"
                "0,0,initial_design,state_for_compliance,12,1e-10,-0.1,0.5\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ScaleManifestError, "timing"):
                parse_linear_solve_history(path)

    def test_heat_linear_solve_parser_accepts_state_and_adjoint_rows_per_evaluation(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "linear-solves.csv"
            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_response,12,1e-10\n"
                "0,0,initial_design,adjoint_for_mean_temperature,13,2e-10\n"
                "1,1,updated_design,state_for_response,14,3e-10\n"
                "1,1,updated_design,adjoint_for_mean_temperature,15,4e-10\n",
                encoding="utf-8",
            )
            rows = parse_linear_solve_history(
                path, physics="heat", require_adjoint=True
            )
        self.assertEqual([row["evaluation"] for row in rows], [0, 0, 1, 1])
        self.assertEqual(rows[1]["solve_role"], "adjoint_for_mean_temperature")
        self.assertEqual(rows[3]["iterations"], 15)

    def test_heat_linear_solve_parser_requires_exactly_one_state_per_evaluation(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "linear-solves.csv"
            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,adjoint_for_mean_temperature,12,1e-10\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ScaleManifestError, "exactly one state_for_response"):
                parse_linear_solve_history(path, physics="heat")

    def test_heat_manifest_summarizes_roles_and_enforces_response_contract(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            manifest = create_manifest(
                ROOT / "cases/minimal-heat.json", "heat-trace-001", "reference"
            )
            history = temporary / "linear-solves.csv"
            history.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,"
                "relative_true_residual,preconditioner_setup_seconds,"
                "preconditioner_apply_seconds\n"
                "0,0,initial_design,state_for_response,12,1e-10,0.25,0.5\n"
                "0,0,initial_design,adjoint_for_mean_temperature,13,2e-10,0,0.4\n"
                "1,1,updated_design,state_for_response,14,3e-10,0,0.6\n"
                "1,1,updated_design,adjoint_for_mean_temperature,15,4e-10,0,0.3\n",
                encoding="utf-8",
            )
            collected = collect_manifest(manifest, linear_solve_path=history)
            self.assertEqual(
                collected["measurements"]["state_and_adjoint_iterations"][
                    "state_for_response"]["maximum"], 14
            )
            self.assertEqual(
                collected["measurements"]["state_and_adjoint_iterations"][
                    "adjoint_for_mean_temperature"]["mean"], 14
            )
            self.assertEqual(
                collected["measurements"]["true_linear_residuals"][
                    "adjoint_for_mean_temperature"]["maximum"], 4e-10
            )
            self.assertEqual(
                collected["measurements"]["preconditioner_setup_seconds"], 0.25
            )
            self.assertAlmostEqual(
                collected["measurements"]["preconditioner_apply_seconds"], 1.8
            )
            self.assertNotIn(
                "preconditioner_setup_seconds", collected["unavailable_metrics"]
            )
            history.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_response,12,1e-10\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ScaleManifestError, "must have an adjoint"):
                collect_manifest(manifest, linear_solve_path=history)

            compliance_manifest = create_manifest(
                ROOT / "cases/minimal-heat-matrix-free.json",
                "heat-compliance-trace-001", "reference",
            )
            history.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_response,12,1e-10\n",
                encoding="utf-8",
            )
            compliance_collected = collect_manifest(
                compliance_manifest, linear_solve_path=history
            )
            self.assertEqual(
                compliance_collected["measurements"]["state_and_adjoint_iterations"][
                    "state_for_response"]["solve_count"], 1
            )

            history.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_response,12,1e-10\n"
                "0,0,initial_design,adjoint_for_mean_temperature,13,2e-10\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ScaleManifestError, "must not have an adjoint"):
                collect_manifest(compliance_manifest, linear_solve_path=history)

            constrained_compliance_manifest = create_manifest(
                ROOT / "cases/c3-heat-2d-csr.json",
                "heat-compliance-with-mean-temperature-constraint-001",
                "reference",
            )
            constrained_compliance = collect_manifest(
                constrained_compliance_manifest, linear_solve_path=history
            )
            self.assertEqual(
                constrained_compliance["measurements"]["state_and_adjoint_iterations"][
                    "adjoint_for_mean_temperature"]["solve_count"], 1
            )

    def test_full_mbb_linear_solve_trace_is_supported(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            manifest = create_manifest(
                ROOT / "cases/mbb-full-center-load-adaptation-smoke.json",
                "mbb-full-trace-001", "routine",
            )
            history = temporary / "linear-solves.csv"
            history.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,"
                "relative_true_residual\n"
                "0,0,initial_design,state_for_compliance,12,1e-12\n",
                encoding="utf-8",
            )
            collected = collect_manifest(manifest, linear_solve_path=history)
            self.assertEqual(
                collected["measurements"]["state_and_adjoint_iterations"]
                ["state_for_compliance"]["maximum"], 12
            )

    def test_three_dimensional_traces_follow_physics_response_contracts(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "linear-solves.csv"
            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_response,8,1e-10\n"
                "0,0,initial_design,adjoint_for_mean_temperature,9,2e-10\n",
                encoding="utf-8",
            )
            heat_manifest = create_manifest(
                ROOT / "cases/heat-mean-temperature-3d.json",
                "heat-3d-trace-001", "reference",
            )
            heat_collected = collect_manifest(
                heat_manifest, linear_solve_path=path
            )
            self.assertEqual(
                heat_collected["measurements"]["state_and_adjoint_iterations"][
                    "adjoint_for_mean_temperature"]["solve_count"], 1
            )

            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_compliance,11,3e-10\n",
                encoding="utf-8",
            )
            elasticity_manifest = create_manifest(
                ROOT / "cases/elasticity-cantilever-16x16x32.json",
                "elasticity-3d-trace-001", "reference",
            )
            elasticity_collected = collect_manifest(
                elasticity_manifest, linear_solve_path=path
            )
            self.assertEqual(
                elasticity_collected["measurements"]["state_and_adjoint_iterations"][
                    "state_for_compliance"]["maximum"], 11
            )

            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_response,8,1e-10\n",
                encoding="utf-8",
            )
            invalid_heat_manifest = create_manifest(
                ROOT / "cases/heat-mean-temperature-3d.json",
                "heat-3d-incomplete-trace-001", "reference",
            )
            with self.assertRaisesRegex(ScaleManifestError, "must have an adjoint"):
                collect_manifest(invalid_heat_manifest, linear_solve_path=path)

    def test_linear_solve_history_rejects_invalid_phase(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "linear-solves.csv"
            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,unknown,state_for_compliance,12,1e-10\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ScaleManifestError, "unknown phase"):
                parse_linear_solve_history(path)

    def test_linear_solve_history_rejects_decreasing_outer_iteration(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "linear-solves.csv"
            path.write_text(
                "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual\n"
                "0,0,initial_design,state_for_compliance,12,1e-10\n"
                "1,2,updated_design,state_for_compliance,14,2e-10\n"
                "2,1,updated_design,state_for_compliance,13,2e-10\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ScaleManifestError, "non-decreasing"):
                parse_linear_solve_history(path)

    def test_reference_case_manifest_records_cell_scale_and_declared_gaps(self):
        case_path = ROOT / "cases/elasticity-cantilever-16x16x32.json"
        manifest = create_manifest(case_path, "reference-smoke-001", "reference")
        self.assertEqual(manifest["case"]["mesh"]["cell_count"], 8192)
        self.assertEqual(manifest["case"]["filter"]["storage"], "csr")
        self.assertEqual(manifest["case"]["settings"]["name"], case_path.stem)
        self.assertEqual(
            manifest["case"]["filter"]["radius_in_cell_widths"],
            {"x": 1.2, "y": 2.4, "z": 4.8},
        )
        self.assertEqual(manifest["acceptance_tiers"], ACCEPTANCE_TIERS)
        self.assertEqual(ACCEPTANCE_TIERS["reference"]["2d_mesh_nx_ny"], [80, 40])
        self.assertEqual(
            ACCEPTANCE_TIERS["large_cpu"]["elasticity_3d_mesh_nx_ny_nz"],
            [64, 32, 32],
        )
        self.assertEqual(
            ACCEPTANCE_TIERS["large_cpu"]["heat_3d_mesh_nx_ny_nz"],
            [40, 40, 40],
        )
        self.assertEqual(
            ACCEPTANCE_TIERS["stretch"]["2d_mesh_nx_ny"], [1024, 512]
        )
        self.assertIn("degrees_of_freedom", manifest["unavailable_metrics"])
        self.assertIn("setup_seconds", manifest["unavailable_metrics"])
        self.assertIsNone(manifest["measurements"]["optimization_loop_seconds"])
        self.assertFalse(
            manifest["protocol"]["stage_capabilities"]["fixed_design_solve"][
                "separate_mode_or_timing"
            ]
        )
        self.assertFalse(
            manifest["protocol"]["stage_capabilities"]["output"][
                "per_iteration_density_control"
            ]
        )
        self.assertEqual(manifest["protocol"]["execution_mode"], "artifact_collection_only")
        self.assertTrue(manifest["protocol"]["output_cadence_supported_by_current_cli"])
        self.assertIsNone(manifest["environment"]["compiler"])
        self.assertIsNone(manifest["environment"]["dependency_versions"])
        self.assertIsNone(manifest["environment"]["build_mode"])
        self.assertIn("compiler", manifest["unavailable_metrics"])
        self.assertIn("dependency_versions", manifest["unavailable_metrics"])
        self.assertIn("build_mode", manifest["unavailable_metrics"])

    def test_collection_records_only_provided_artifact_metrics(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            manifest = create_manifest(
                ROOT / "cases/elasticity-cantilever-16x16x32.json",
                "collect-smoke-001", "reference",
            )
            history = temporary / "history.csv"
            history.write_text(
                "iteration,compliance,volume_fraction,max_design_change,"
                "material_interpolation,material_parameter,projection_beta,gray_fraction\n"
                "0,12.0,0.4,0.0,SIMP,3.0,0.0,0.3\n"
                "1,10.0,0.4,0.05,SIMP,3.0,0.0,0.25\n"
                "2,9.0,0.4,0.02,SIMP,3.0,0.0,0.2\n",
                encoding="utf-8",
            )
            timing = temporary / "time.txt"
            timing.write_text(
                "Elapsed (wall clock) time (h:mm:ss or m:ss): 0:02.50\n"
                "Maximum resident set size (kbytes): 1024\n",
                encoding="utf-8",
            )
            density = temporary / "density.vtu"
            density.write_bytes(b"tiny fixture")
            optimization_summary = temporary / "optimization.json"
            optimization_summary.write_text(json.dumps({
                "schema_version": 1,
                "physics": "elasticity",
                "initial_objective": 12.0,
                "final_objective": 9.0,
                "volume_fraction": 0.4,
                "optimization_dofs": 12345,
                "filter_neighbor_count": 24567,
                "filter_storage": "csr",
                "iterations": 2,
                "stop_reason": "iteration_limit",
            }), encoding="utf-8")
            collected = collect_manifest(
                manifest,
                history_path=history,
                time_path=timing,
                artifacts={"density_field": density},
                optimization_summary_path=optimization_summary,
            )
        self.assertEqual(collected["status"], "collected")
        self.assertEqual(collected["measurements"]["outer_iterations"], 2)
        self.assertEqual(collected["measurements"]["initial_objective"], 12.0)
        self.assertEqual(collected["measurements"]["final_objective"], 9.0)
        self.assertEqual(collected["measurements"]["stop_reason"], "iteration_limit")
        self.assertEqual(collected["measurements"]["optimization_dofs"], 12345)
        self.assertNotIn("optimization_dofs", collected["unavailable_metrics"])
        self.assertEqual(collected["measurements"]["filter_neighbor_count"], 24567)
        self.assertEqual(collected["case"]["filter"]["neighbor_count"], 24567)
        self.assertEqual(collected["case"]["filter"]["storage"], "csr")
        self.assertNotIn("filter_neighbor_count", collected["unavailable_metrics"])
        with tempfile.TemporaryDirectory() as mismatch_directory:
            mismatched_summary = Path(mismatch_directory) / "optimization.json"
            mismatched_summary.write_text(json.dumps({
                "schema_version": 1,
                "physics": "elasticity",
                "initial_objective": 12.0,
                "final_objective": 9.0,
                "volume_fraction": 0.4,
                "optimization_dofs": 12345,
                "filter_neighbor_count": 0,
                "filter_storage": "on_the_fly",
                "iterations": 2,
                "stop_reason": "iteration_limit",
            }), encoding="utf-8")
            with self.assertRaisesRegex(ScaleManifestError, "does not match the case"):
                collect_manifest(manifest, optimization_summary_path=mismatched_summary)
        self.assertEqual(collected["measurements"]["elapsed_wall_seconds"], 2.5)
        self.assertEqual(collected["measurements"]["peak_host_rss_bytes"], 1024 * 1024)
        self.assertEqual(collected["measurements"]["artifact_bytes"]["density_field"], 12)
        self.assertGreater(
            collected["measurements"]["artifact_bytes"]["optimization_summary"], 0
        )
        self.assertIsNone(collected["measurements"]["setup_seconds"])
        self.assertIn("fixed_design_solve_seconds", collected["unavailable_metrics"])

    def test_collection_verifies_beso_stability_stop_history(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            manifest = create_manifest(
                ROOT / "cases/beso-stability-smoke-16x8.json",
                "beso-stability-001", "reference",
            )
            history = temporary / "history.csv"
            history.write_text(
                "iteration,compliance,volume_fraction,max_design_change,"
                "material_interpolation,material_parameter,projection_beta,gray_fraction\n"
                "0,21.0,0.3984375,0.0,SIMP,1.0,0.0,0.0\n"
                "1,21.0,0.3984375,0.0,SIMP,1.0,0.0,0.0\n"
                "2,21.0,0.3984375,0.0,SIMP,1.0,0.0,0.0\n"
                "3,21.0,0.3984375,0.0,SIMP,1.0,0.0,0.0\n"
                "4,21.0,0.3984375,0.0,SIMP,1.0,0.0,0.0\n",
                encoding="utf-8",
            )
            summary = temporary / "optimization.json"
            summary.write_text(json.dumps({
                "schema_version": 1,
                "physics": "elasticity",
                "initial_objective": 22.0,
                "final_objective": 21.0,
                "volume_fraction": 0.3984375,
                "optimization_dofs": 306,
                "filter_neighbor_count": 0,
                "filter_storage": "on_the_fly",
                "iterations": 4,
                "stop_reason": "beso_stability_window",
            }), encoding="utf-8")
            collected = collect_manifest(
                manifest, history_path=history,
                optimization_summary_path=summary,
            )
        self.assertEqual(
            collected["measurements"]["stop_reason"], "beso_stability_window"
        )

    def test_schema_is_valid_json_and_versions_the_manifest(self):
        schema = json.loads((ROOT / "benchmarks/scale_manifest.schema.json").read_text())
        self.assertEqual(schema["properties"]["format"]["const"], "TO_D2_SCALE_MANIFEST")
        self.assertEqual(schema["properties"]["schema_version"]["const"], 1)
        self.assertIn(
            "stop_reason",
            schema["properties"]["measurements"]["properties"],
        )
        self.assertIn(
            "optimization_dofs",
            schema["properties"]["measurements"]["properties"],
        )
        self.assertIn(
            "filter_neighbor_count",
            schema["properties"]["measurements"]["properties"],
        )
        self.assertIn(
            "restart_checkpoint",
            schema["properties"]["protocol"]["properties"],
        )
        manifest = create_manifest(
            ROOT / "cases/mbb-full-center-load-adaptation-smoke.json",
            "schema-defaults-001", "routine",
        )
        self.assertIn(
            "projection_volume_correction_seconds",
            manifest["measurements"],
        )


if __name__ == "__main__":
    unittest.main()
