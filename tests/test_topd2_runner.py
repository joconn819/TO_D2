import json
import math
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import load_case
from topd2 import (_case_realization_attachments, _domain_role_map, _regional_volumes,
                   _stage_initial_design)

sys.path.insert(0, str(ROOT / "tests"))
from test_density_input import write_fixture
from test_voxel_surface import write_ascii_hex_vtu


class CaseRunnerTests(unittest.TestCase):
    def test_regional_volumes_distinguish_material_and_keepout(self):
        for spacing in ([0.5, 0.25], [0.5, 0.25, 0.5]):
            role_map = {
                "cell_spacing_xy" if len(spacing) == 2 else "cell_spacing_xyz": spacing,
                "role_counts": {"design": 6, "nondesign_solid": 2, "nondesign_void": 1},
            }
            volume = _regional_volumes(role_map, 0.4, 0.001)
            cell = math.prod(spacing)
            self.assertAlmostEqual(volume["design_material"], 2.4 * cell)
            self.assertAlmostEqual(volume["fixed_solid"], 2 * cell)
            self.assertAlmostEqual(volume["keepout"], cell)
            self.assertAlmostEqual(volume["total_material"], 4.4 * cell)
            self.assertAlmostEqual(volume["total_domain"], 9 * cell)
            self.assertAlmostEqual(volume["keepout_ersatz_density_volume"], 0.001 * cell)

    def test_runner_stages_q2_initial_design_in_structured_order(self):
        case_path = ROOT / "cases/elasticity-cantilever-q2-optimized-field-8x8x16.json"
        case = load_case(case_path)
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory = Path(temporary_directory)
            staged_json, csv_path = _stage_initial_design(
                case, case_path, directory)
            self.assertEqual(json.loads(staged_json.read_text()), json.loads(
                (ROOT / "cases/elasticity-cantilever-q2-optimized-field-8x8x16-density.json")
                .read_text()))
            lines = csv_path.read_text().splitlines()
            self.assertEqual(lines[0], "active_design_index,design_value")
            self.assertEqual(len(lines), 1025)
            self.assertTrue(lines[1].startswith("0,"))
            self.assertTrue(lines[-1].startswith("1023,"))

    def test_l_bracket_case_run_realizes_stl_with_named_groups(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads(
                (ROOT / "cases/l-bracket-40x40.json").read_text()
            )
            case["operator_representation"] = "matrix_free_portable"
            case["linear_solver"] = "CGJacobi"
            case["optimization"]["change_tolerance"] = .0125
            case["realization"]["enabled"] = True
            handle = tempfile.NamedTemporaryFile(
                mode="w", suffix=".json", dir=ROOT / "cases", delete=False
            )
            json.dump(case, handle)
            handle.close()
            case_path = Path(handle.name)
            self.addCleanup(case_path.unlink, missing_ok=True)
            resolved_case = load_case(case_path)
            mesh = resolved_case["mesh"]
            nx, ny = mesh["effective_subdivisions"]
            origin_x, origin_y = mesh["origin"][:2]
            spacing_x, spacing_y = mesh["cell_spacing"][:2]
            coordinates = list(reversed(mesh["active_cells_xy"]))
            centers = [
                [origin_x + (x + 0.5) * spacing_x,
                 origin_y + (y + 0.5) * spacing_y]
                for x, y in coordinates
            ]
            payload_path = temporary / "payload.json"
            payload_path.write_text(json.dumps({
                "active_cells": len(coordinates),
                "active_domain_measure": mesh["active_domain_measure"],
                "applied_vertical_resultant": -200000.0,
                "dofs": 2210,
                "final_active_volume_fraction": 1.0,
                "final_compliance": 100.0,
                "history": [{
                    "iteration": 0, "compliance": 100.0,
                    "volume_fraction": 1.0, "max_design_change": 0.0,
                    "relative_solve_residual": 1e-12,
                }],
                "final_density_active_cell_order": [0.9] * len(coordinates),
                "final_cell_centers_active_cell_order": centers,
            }), encoding="utf-8")
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                "assert sys.argv[sys.argv.index('--operator-representation')+1] == 'matrix_free_portable'\n"
                "if '--gmsh-elasticity-optimize' in sys.argv:\n"
                "  assert float(sys.argv[sys.argv.index('--change-tolerance')+1]) == .0125\n"
                "if '--gmsh-elasticity-solid-reanalysis' in sys.argv:\n"
                "  print(json.dumps({'dofs': 2210, 'retained_cells': 429,"
                "   'compliance': 108.98, 'maximum_displacement': 0.00058,"
                "   'applied_vertical_force': -200000.0,"
                "   'vertical_support_reaction': 200000.0,"
                "   'relative_free_residual': 1e-12,"
                "   'relative_vertical_force_imbalance': 1e-12}))\n"
                "else:\n"
                f"  print(pathlib.Path({str(payload_path)!r}).read_text())\n"
            )
            executable.chmod(0o755)
            output_directory = temporary / "outputs"
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            stem = resolved_case["name"]
            realization = json.loads(
                (output_directory / f"{stem}.realization.json").read_text()
            )
            self.assertTrue(realization["validation"]["watertight"])
            self.assertTrue(
                realization["validation"]["notch_cells_preserved_as_void"]
            )
            self.assertEqual(
                (output_directory / f"{stem}.stl").stat().st_size > 0, True
            )
            solid = json.loads(
                (output_directory / f"{stem}.solid-reanalysis.json").read_text()
            )
            self.assertEqual(solid["retained_cells"], 429)
            self.assertEqual(solid["applied_vertical_force"], -200000.0)
            self.assertEqual(solid["vertical_support_reaction"], 200000.0)
            mask_rows = (output_directory / f"{stem}.solid-mask.csv").read_text()
            self.assertEqual(len(mask_rows.splitlines()), 1025)

    def test_l_bracket_case_run_archives_active_cell_outputs(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            recorded = temporary / "arguments.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                f"pathlib.Path({str(recorded)!r}).write_text(json.dumps(sys.argv[1:]))\n"
                "print(json.dumps({"
                "'active_cells': 1024, 'active_domain_measure': 0.64,"
                "'applied_vertical_resultant': -200000.0, 'dofs': 2210,"
                "'final_active_volume_fraction': 0.4, 'final_compliance': 100.0,"
                "'history': [{'iteration': 0, 'compliance': 100.0,"
                "'volume_fraction': 0.4, 'max_design_change': 0.0,"
                "'relative_solve_residual': 1e-12}],"
                "'final_density_active_cell_order': [0.4] * 1024,"
                "'final_cell_centers_active_cell_order': [[(i % 40 + 0.5) / 40,"
                "(i // 40 + 0.5) / 40] for i in range(1024)]}))\n"
            )
            executable.chmod(0o755)
            output_directory = temporary / "outputs"
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(ROOT / "cases/l-bracket-40x40.json"),
                 "--executable", str(executable), "--backend", "cuda",
                 "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            args = json.loads(recorded.read_text())
            forwarded = dict(zip(args[::2], args[1::2]))
            self.assertEqual(forwarded["--clamp-boundary-physical-id"], "1")
            self.assertEqual(forwarded["--load-boundary-physical-id"], "2")
            self.assertEqual(forwarded["--vertical-resultant"], "-200000.0")
            self.assertEqual(forwarded["--backend"], "cuda")

            stem = "l-bracket-40x40-mma-simp"
            resolved = json.loads(
                (output_directory / f"{stem}.resolved.json").read_text()
            )
            self.assertEqual(
                resolved["mesh"]["active_cell_order"],
                "deal.II active_cell_index",
            )
            self.assertEqual(resolved["mesh"]["active_cell_count"], 1024)
            self.assertEqual(
                (output_directory / f"{stem}.density.csv").read_text().splitlines()[:3],
                ["active_cell_index,density", "0,0.4", "1,0.4"],
            )
            self.assertEqual(
                len((output_directory / f"{stem}.history.csv").read_text().splitlines()),
                2,
            )
            centers = (output_directory / f"{stem}.cell-centers.csv").read_text()
            self.assertEqual(centers.splitlines()[:3], [
                "active_cell_index,x_center,y_center",
                "0,0.0125,0.0125",
                "1,0.0375,0.0125",
            ])
            metrics = json.loads(
                (output_directory / f"{stem}.optimization.json").read_text()
            )
            self.assertEqual(metrics["density_order"],
                             "deal.II active_cell_index")
            self.assertEqual(metrics["active_cell_centers_csv"],
                             str(output_directory / f"{stem}.cell-centers.csv"))

    def test_fixed_density_reference_forwards_zero_update_mode(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case_path = temporary / "fixed-heat.json"
            case_path.write_text(json.dumps({
                "name": "fixed-heat",
                "physics": "heat",
                "run_mode": "fixed_density_reference",
                "optimization": {"iterations": 0},
            }))
            recorded = temporary / "arguments.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                f"pathlib.Path({str(recorded)!r}).write_text(json.dumps(sys.argv[1:]))\n"
            )
            executable.chmod(0o755)
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(temporary / "out")],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            args = json.loads(recorded.read_text())
            forwarded = dict(zip(args[::2], args[1::2]))
            self.assertEqual(forwarded["--iterations"], "0")
            self.assertEqual(forwarded["--fixed-density-reference"], "true")
            resolved = json.loads(
                (temporary / "out/fixed-heat.resolved.json").read_text()
            )
            self.assertEqual(resolved["run_mode"], "fixed_density_reference")

    def test_sampled_heat_source_uses_file_argument_and_replay_copy(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case_path = temporary / "sampled-heat.json"
            samples = temporary / "source.csv"
            samples.write_text("0,1\n2,3\n", encoding="utf-8")
            case_path.write_text(json.dumps({
                "name": "sampled-heat",
                "physics": "heat",
                "benchmark": "volume_to_sink",
                "load": {"sampled_source": "source.csv"},
            }))
            recorded_arguments = temporary / "arguments.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                f"pathlib.Path({str(recorded_arguments)!r}).write_text(json.dumps(sys.argv[1:]))\n"
            )
            executable.chmod(0o755)
            output_directory = temporary / "outputs"
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            forwarded = json.loads(recorded_arguments.read_text())
            resolved = dict(zip(forwarded[::2], forwarded[1::2]))
            self.assertEqual(
                resolved["--heat-source-samples-csv"],
                str(output_directory / "sampled-heat.sampled-source.csv"),
            )
            saved = json.loads(
                (output_directory / "sampled-heat.resolved.json").read_text()
            )
            self.assertEqual(saved["load"]["sampled_source"],
                             "sampled-heat.sampled-source.csv")
            self.assertEqual(
                (output_directory / saved["load"]["sampled_source"]).read_text(),
                samples.read_text(),
            )

    def test_sampled_heat_boundary_temperature_maps_are_staged(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads(
                (ROOT / "cases/implicit-clipped-circle-heat-xmin-dirichlet-reference.json")
                .read_text(encoding="utf-8")
            )
            case["name"] = "sampled-temperature-map"
            level_set_name = case["mesh"]["samples_file"]
            (temporary / level_set_name).write_bytes(
                (ROOT / "cases" / level_set_name).read_bytes()
            )
            boundary_name = "temperature-map.csv"
            (temporary / boundary_name).write_text(
                "\n".join(",".join(str(i / 32) for i in range(33))
                          for _ in range(33)) + "\n",
                encoding="utf-8",
            )
            case["implicit_heat_reference"][
                "dirichlet_box_boundary_samples_files"] = {"10": boundary_name}
            case_path = temporary / "sampled-temperature-map.json"
            case_path.write_text(json.dumps(case), encoding="utf-8")
            recorded_arguments = temporary / "arguments.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                f"pathlib.Path({str(recorded_arguments)!r}).write_text(json.dumps(sys.argv[1:]))\n"
                "print('{}')\n",
                encoding="utf-8",
            )
            executable.chmod(0o755)
            output_directory = temporary / "outputs"
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            forwarded = json.loads(recorded_arguments.read_text())
            resolved = dict(zip(forwarded[::2], forwarded[1::2]))
            resolved_path = Path(resolved["--sampled-heat-reference"])
            saved = json.loads(resolved_path.read_text(encoding="utf-8"))
            staged_name = saved["implicit_heat_reference"][
                "dirichlet_box_boundary_samples_files"]["10"]
            self.assertEqual(staged_name, "sampled-temperature-map.boundary-tag-10.csv")
            self.assertEqual(
                (output_directory / staged_name).read_text(encoding="utf-8"),
                (temporary / boundary_name).read_text(encoding="utf-8"),
            )

    def test_domain_regions_are_canonicalized_archived_and_forwarded(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case_path = temporary / "domain-regions.json"
            case_path.write_text(json.dumps({
                "name": "domain-regions",
                "physics": "heat",
                "benchmark": "volume_to_sink",
                "mesh": {"nx": 4, "ny": 4, "width": 1.0, "height": 1.0},
                "domain_regions": [{
                    "name": "right-rim",
                    "role": "nondesign_solid",
                    "bounds": {
                        "x": [0.7500000000001, 1.0000000000001],
                        "y": [0.0, 1.0],
                    },
                }],
            }))
            recorded_arguments = temporary / "arguments.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                f"pathlib.Path({str(recorded_arguments)!r}).write_text(json.dumps(sys.argv[1:]))\n"
            )
            executable.chmod(0o755)
            output_directory = temporary / "outputs"
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(recorded_arguments.read_text())
            forwarded = dict(zip(arguments[::2], arguments[1::2]))
            parsed_regions = json.loads(forwarded["--domain-regions-json"])
            expected = [{
                "name": "right-rim",
                "role": "nondesign_solid",
                "bounds": {"x": [0.75, 1.0], "y": [0.0, 1.0]},
            }]
            self.assertEqual(parsed_regions, expected)
            resolved = json.loads(
                (output_directory / "domain-regions.resolved.json").read_text()
            )
            self.assertEqual(resolved["domain_regions"], expected)
            role_map = json.loads(
                (output_directory / "domain-regions.domain-regions.json").read_text()
            )
            self.assertEqual(role_map["dimensions_xy"], [4, 4])
            self.assertEqual(role_map["role_counts"], {
                "design": 12, "nondesign_solid": 4, "nondesign_void": 0,
            })
            self.assertEqual(
                role_map["rows_yx_run_length_encoded"],
                [[[0, 3], [1, 1]]] * 4,
            )

    def test_3d_domain_role_map_uses_z_y_x_run_length_order(self):
        case = {
            "dimension": 3,
            "mesh": {
                "type": "generated_box",
                "effective_subdivisions": [2, 2, 2],
                "origin": [0.0, 0.0, 0.0],
                "width": 1.0, "height": 1.0, "depth": 1.0,
            },
            "domain_regions": [{
                "name": "left-column",
                "role": "nondesign_solid",
                "bounds": {
                    "x": [0.0, 0.5],
                    "y": [0.0, 1.0],
                    "z": [0.0, 1.0],
                },
            }],
        }
        role_map = _domain_role_map(case)
        self.assertEqual(role_map["dimensions_xyz"], [2, 2, 2])
        self.assertEqual(role_map["origin_xyz"], [0.0, 0.0, 0.0])
        self.assertEqual(role_map["cell_spacing_xyz"], [0.5, 0.5, 0.5])
        self.assertEqual(role_map["role_counts"], {
            "design": 4, "nondesign_solid": 4, "nondesign_void": 0,
        })
        self.assertEqual(role_map["layers_zyx_run_length_encoded"], [
            [[[1, 1], [0, 1]], [[1, 1], [0, 1]]],
            [[[1, 1], [0, 1]], [[1, 1], [0, 1]]],
        ])

    def test_3d_elasticity_domain_regions_are_archived_and_forwarded(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case_path = temporary / "elasticity-3d-domain-regions.json"
            case = {
                "name": "elasticity-3d-domain-regions",
                "physics": "elasticity",
                "benchmark": "cantilever",
                "formulation": "NAND",
                "dimension": 3,
                "optimizer": "MMA",
                "linear_solver": "CGJacobi",
                "mesh": {
                    "type": "generated_box",
                    "nx": 6, "ny": 4, "nz": 3,
                    "width": 2.0, "height": 1.0, "depth": 1.0,
                },
                "load": {
                    "vertical_traction": -1.0,
                    "patch": {
                        "center_y": 0.5, "center_z": 0.5,
                        "width_y": 0.2, "width_z": 0.2,
                    },
                },
                "domain_regions": [
                    {
                        "name": "solid-web",
                        "role": "nondesign_solid",
                        "bounds": {
                            "x": [2.0 / 3.0, 1.0],
                            "y": [0.0, 1.0],
                            "z": [0.0, 1.0],
                        },
                    },
                    {
                        "name": "load-face-corner-keepout",
                        "role": "nondesign_void",
                        "bounds": {
                            "x": [5.0 / 3.0, 2.0],
                            "y": [0.0, 0.25],
                            "z": [0.0, 1.0 / 3.0],
                        },
                    },
                ],
            }
            case_path.write_text(json.dumps(case))
            recorded_arguments = temporary / "arguments.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                f"pathlib.Path({str(recorded_arguments)!r}).write_text(json.dumps(sys.argv[1:]))\n"
            )
            executable.chmod(0o755)
            output_directory = temporary / "outputs"
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(recorded_arguments.read_text())
            forwarded = dict(zip(arguments[::2], arguments[1::2]))
            parsed_regions = json.loads(forwarded["--domain-regions-json"])
            resolved = json.loads(
                (output_directory /
                 "elasticity-3d-domain-regions.resolved.json").read_text()
            )
            self.assertEqual(parsed_regions, resolved["domain_regions"])
            role_map = json.loads(
                (output_directory /
                 "elasticity-3d-domain-regions.domain-regions.json").read_text()
            )
            self.assertEqual(role_map["dimensions_xyz"], [6, 4, 3])
            self.assertEqual(role_map["role_counts"], {
                "design": 59, "nondesign_solid": 12, "nondesign_void": 1,
            })
            self.assertEqual(role_map["layers_zyx_run_length_encoded"], [
                [
                    [[0, 2], [1, 1], [0, 2], [2, 1]],
                    [[0, 2], [1, 1], [0, 3]],
                    [[0, 2], [1, 1], [0, 3]],
                    [[0, 2], [1, 1], [0, 3]],
                ],
                [
                    [[0, 2], [1, 1], [0, 3]],
                    [[0, 2], [1, 1], [0, 3]],
                    [[0, 2], [1, 1], [0, 3]],
                    [[0, 2], [1, 1], [0, 3]],
                ],
                [
                    [[0, 2], [1, 1], [0, 3]],
                    [[0, 2], [1, 1], [0, 3]],
                    [[0, 2], [1, 1], [0, 3]],
                    [[0, 2], [1, 1], [0, 3]],
                ],
            ])

    def test_sampled_sources_on_heat_load_cases_are_archived_and_forwarded(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case_path = temporary / "sampled-heat-cases.json"
            samples = {
                "left": "0,1\n2,3\n",
                "right": "3,2\n1,0\n",
            }
            for name, content in samples.items():
                (temporary / f"{name}.csv").write_text(content, encoding="utf-8")
            case_path.write_text(json.dumps({
                "name": "sampled-heat-cases",
                "physics": "heat",
                "benchmark": "volume_to_sink",
                "load": {"cases": [
                    {"name": name, "weight": 0.5, "heat_source": 1.0,
                     "source_regions": [], "sampled_source": f"{name}.csv"}
                    for name in samples
                ]},
            }))
            recorded_arguments = temporary / "arguments.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, sys\n"
                f"pathlib.Path({str(recorded_arguments)!r}).write_text(json.dumps(sys.argv[1:]))\n"
            )
            executable.chmod(0o755)
            output_directory = temporary / "outputs"
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            forwarded = json.loads(recorded_arguments.read_text())
            arguments = dict(zip(forwarded[::2], forwarded[1::2]))
            cli_cases = json.loads(arguments["--heat-load-cases-json"])
            saved = json.loads(
                (output_directory / "sampled-heat-cases.resolved.json").read_text()
            )
            for cli_case, saved_case in zip(cli_cases, saved["load"]["cases"]):
                copy_name = f"sampled-heat-cases.{cli_case['name']}.sampled-source.csv"
                self.assertEqual(cli_case["sampled_source"],
                                 str((output_directory / copy_name).resolve()))
                self.assertEqual(saved_case["sampled_source"], copy_name)
                self.assertEqual((output_directory / copy_name).read_text(),
                                 samples[cli_case["name"]])

    def test_q2_heat_degree_is_forwarded_to_application(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case_path = temporary / "q2-heat.json"
            case_path.write_text(json.dumps({
                "name": "q2-heat",
                "physics": "heat",
                "discretization": {"polynomial_degree": 2},
                "mesh": {"nx": 4, "ny": 3,
                         "width": 1.0, "height": 1.0},
            }))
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
            self.assertEqual(resolved["--fe-degree"], "2")

    def test_refined_2d_attachments_cover_the_same_base_cells(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            case_path = Path(temporary_directory) / "refined-attachments.json"
            case_path.write_text(json.dumps({
                "name": "refined-attachments",
                "mesh": {"nx": 2, "ny": 2, "refinement_level": 1},
                "realization": {
                    "enabled": True,
                    "attachments": [
                        {"name": "clamp", "kind": "support", "side": "left",
                         "start": 0, "end": 1},
                        {"name": "load", "kind": "load", "side": "right",
                         "start": 1, "end": 1},
                    ],
                },
            }))
            case = load_case(case_path)
            attachments = _case_realization_attachments(case)
            self.assertEqual(attachments[0].cells,
                             ((0, 0), (0, 1), (0, 2), (0, 3)))
            self.assertEqual(attachments[1].cells, ((3, 2), (3, 3)))

    def test_sand_case_is_rejected_before_application_lookup(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads((ROOT / "cases/minimal.json").read_text())
            case["formulation"] = "SAND"
            case_path = temporary / "sand-case.json"
            case_path.write_text(json.dumps(case))

            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(temporary / "missing-app")],
                capture_output=True, text=True, check=False,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("does not support formulation=SAND", result.stderr)
            self.assertNotIn("application executable not found", result.stderr)

    def test_backend_override_cannot_bypass_native_matrix_free_preflight(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads((ROOT / "cases/minimal.json").read_text())
            case["name"] = "native-matrix-free-backend-override"
            case["operator_representation"] = "matrix_free_cpu"
            case["linear_solver"] = "CGJacobi"
            case_path = temporary / "matrix-free-case.json"
            case_path.write_text(json.dumps(case))
            invocation_marker = temporary / "app-was-invoked"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "from pathlib import Path\n"
                f"Path({str(invocation_marker)!r}).write_text('invoked')\n"
            )
            executable.chmod(0o755)
            output_directory = temporary / "outputs"

            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--backend", "cuda", "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("matrix_free_cpu requires the serial backend", result.stderr)
            self.assertFalse(invocation_marker.exists())
            self.assertFalse(output_directory.exists())

    def test_realize_command_reuses_saved_2d_density_field(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            density_field = write_fixture(temporary / "saved-density.vtu")
            case = json.loads((ROOT / "cases/minimal.json").read_text())
            case["name"] = "realize-existing-field"
            case["mesh"].update({"nx": 2, "ny": 1, "width": 2.0, "height": 1.0})
            case["realization"] = {
                "enabled": True,
                "threshold": 0.5,
                "extrusion_thickness": 0.05,
                "units": "m",
                "attachments": [
                    {"name": "clamp", "kind": "support", "side": "left",
                     "start": 0, "end": 0},
                    {"name": "load", "kind": "load", "side": "right",
                     "start": 0, "end": 0},
                ],
            }
            case_path = temporary / "case.json"
            case_path.write_text(json.dumps(case))
            output_directory = temporary / "realized"

            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "realize",
                 str(case_path), "--density-field", str(density_field),
                 "--output-dir", str(output_directory), "--source-run-id",
                 "original-optimization-run"],
                capture_output=True, text=True, check=False,
            )

            prefix = output_directory / case["name"]
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(Path(str(prefix) + ".profile.json").is_file())
            self.assertTrue(Path(str(prefix) + ".stl").is_file())
            record = json.loads(Path(str(prefix) + ".realization.json").read_text())
            self.assertEqual(record["source_run_id"], "original-optimization-run")

    def test_realize_command_exports_3d_voxel_artifacts(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            density_field = write_ascii_hex_vtu(
                temporary / "saved-density-3d.vtu", [0.0] * 8,
                nx=2, ny=2, nz=2, spacing=(1., .5, .5),
            )
            case = json.loads(
                (ROOT / "cases/elasticity-cantilever-16x16x32-realization.json")
                .read_text()
            )
            case["name"] = "realize-existing-3d-field"
            case["mesh"].update({"nx": 2, "ny": 2, "nz": 2})
            case_path = temporary / "case-3d.json"
            case_path.write_text(json.dumps(case))
            output_directory = temporary / "realized"

            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "realize",
                 str(case_path), "--density-field", str(density_field),
                 "--output-dir", str(output_directory)],
                capture_output=True, text=True, check=False,
            )

            prefix = output_directory / case["name"]
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(Path(str(prefix) + ".stl").is_file())
            self.assertTrue(Path(str(prefix) + ".mask.bin").is_file())
            record = json.loads(Path(str(prefix) + ".realization.json").read_text())
            self.assertEqual(record["mesh"]["dimensions"], [2, 2, 2])
            case["mesh"]["origin"] = [0., 0., .25]
            case_path.write_text(json.dumps(case))
            rejected = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "realize",
                 str(case_path), "--density-field", str(density_field),
                 "--output-dir", str(temporary/"mismatch")],
                capture_output=True, text=True, check=False)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn("does not match the case box", rejected.stderr)

    def test_optimization_only_mode_disables_case_realization(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads((ROOT / "cases/minimal.json").read_text())
            case["name"] = "skip-realization"
            case["realization"] = {
                "enabled": True,
                "threshold": 0.5,
                "extrusion_thickness": 0.05,
                "units": "m",
                "attachments": [
                    {"name": "support", "kind": "support", "side": "left",
                     "start": 0, "end": 3},
                    {"name": "load", "kind": "load", "side": "right",
                     "start": 0, "end": 3},
                ],
            }
            case_path = temporary / "case.json"
            case_path.write_text(json.dumps(case))
            executable = temporary / "fake-topd2"
            executable.write_text("#!/usr/bin/env python3\n")
            executable.chmod(0o755)

            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(temporary / "out"), "--no-realization"],
                capture_output=True, text=True, check=False,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            resolved = json.loads(
                (temporary / "out/skip-realization.resolved.json").read_text()
            )
            self.assertFalse(resolved["realization"]["enabled"])
            self.assertFalse((temporary / "out/skip-realization.profile.json").exists())

    def test_forwards_application_to_gnu_time_wrapper(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads((ROOT / "cases/minimal.json").read_text())
            case["optimization"].update({
                "minimum_density": 0.05,
                "minimum_stiffness_ratio": 0.02,
            })
            case_path = temporary / "case.json"
            case_path.write_text(json.dumps(case))
            executable = temporary / "fake-topd2"
            executable.write_text("#!/usr/bin/env python3\n")
            executable.chmod(0o755)
            gnu_time = temporary / "fake-time"
            gnu_time.write_text(
                "#!/usr/bin/env python3\n"
                "import pathlib, subprocess, sys\n"
                "assert sys.argv[1] == '-v' and sys.argv[2] == '-o'\n"
                "args = sys.argv[4:]\n"
                "assert args[args.index('--minimum-density') + 1] == '0.05'\n"
                "assert args[args.index('--minimum-stiffness-ratio') + 1] == '0.02'\n"
                "assert args[args.index('--minimum-conductivity-ratio') + 1] == '0.001'\n"
                "pathlib.Path(sys.argv[3]).write_text("
                "'Elapsed (wall clock) time (h:mm:ss or m:ss): 0:00.25\\n'"
                "+ 'Maximum resident set size (kbytes): 42\\n')\n"
                "raise SystemExit(subprocess.run(sys.argv[4:]).returncode)\n"
            )
            gnu_time.chmod(0o755)
            time_log = temporary / "gnu-time.txt"

            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(temporary / "out"), "--gnu-time",
                 str(gnu_time), "--gnu-time-log", str(time_log)],
                capture_output=True, text=True, check=False,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(time_log.is_file())
            self.assertIn("Maximum resident set size", time_log.read_text())

    def test_forwards_heat_conductivity_floor_to_application(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            case = json.loads((ROOT / "cases/minimal-heat.json").read_text())
            case["name"] = "heat-conductivity-floor"
            case["optimization"]["minimum_conductivity_ratio"] = 0.025
            case["optimization"]["filter_storage"] = "on_the_fly"
            case_path = temporary / "heat-case.json"
            case_path.write_text(json.dumps(case))
            capture_path = temporary / "captured-args.json"
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n"
            )
            executable.chmod(0o755)
            environment = {**os.environ, "CAPTURE_ARGS": str(capture_path)}

            result = subprocess.run(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(temporary / "out"), "--no-realization"],
                capture_output=True, text=True, env=environment, check=False,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text())
            self.assertEqual(
                arguments[arguments.index("--minimum-conductivity-ratio") + 1],
                "0.025",
            )
            self.assertEqual(
                arguments[arguments.index("--filter-storage") + 1],
                "on_the_fly",
            )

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

    def test_runs_3d_voxel_realization_with_boundary_attachments(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            fixture = write_ascii_hex_vtu(
                temporary / "fixture.vtu", [0.0] * 8, nx=2, ny=2, nz=2, spacing=(1., .5, .5)
            )
            case = json.loads((ROOT / "cases/elasticity-cantilever-16x16x32.json").read_text())
            case.update({"name": "realizable-cantilever-3d", "dimension": 3})
            case["mesh"].update({"nx": 2, "ny": 2, "nz": 2})
            case["optimization"]["iterations"] = 1
            case["realization"] = {
                "enabled": True,
                "threshold": 0.5,
                "units": "m",
                "attachments": [
                    {"name": "clamp-left", "kind": "support", "face": "x_min",
                     "ranges": {"y": [0.0, 1.0], "z": [0.0, 1.0]}},
                    {"name": "centered-load", "kind": "load", "face": "x_max",
                     "ranges": {"y": [0.4, 0.6], "z": [0.4, 0.6]}},
                ],
            }
            case_path = temporary / "realizable-case-3d.json"
            case_path.write_text(json.dumps(case))
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, shutil, sys\n"
                "if '--solid-voxel-record' in sys.argv:\n"
                "  output = pathlib.Path(sys.argv[sys.argv.index('--solid-output') + 1])\n"
                "  output.write_text(json.dumps({'analysis': 'solid_only_elasticity_3d',"
                " 'retained_voxels': 5, 'compliance': 2.0}))\n"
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
            self.assertIn("3D voxel STL, binary mask, and solid reanalysis exported",
                          result.stderr)
            self.assertTrue(Path(str(prefix) + ".stl").is_file())
            record_path = Path(str(prefix) + ".realization.json")
            self.assertTrue(record_path.is_file())
            self.assertTrue(Path(str(prefix) + ".mask.bin").is_file())
            record = json.loads(record_path.read_text())
            self.assertEqual(record["geometry"]["threshold_retained_voxel_count"], 0)
            # The centered 0.2-by-0.2 patch intersects all four whole voxels
            # on this coarse 2-by-2 face; the full clamp adds the other four.
            self.assertEqual(record["geometry"]["attachment_added_voxel_count"], 8)
            self.assertEqual([item["name"] for item in record["attachments"]],
                             ["clamp-left", "centered-load"])
            reanalysis = json.loads(
                Path(str(prefix) + ".reanalysis.json").read_text()
            )
            self.assertEqual(reanalysis["analysis"], "solid_only_elasticity_3d")

    def test_runs_3d_heat_voxel_realization_and_sink_reanalysis(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            fixture = write_ascii_hex_vtu(
                temporary / "heat-fixture.vtu", [0.0] * 8,
                nx=2, ny=2, nz=2, spacing=(.5, .5, .5),
            )
            case = json.loads(
                (ROOT / "cases/heat-volume-to-sink-3d-realization.json").read_text()
            )
            case.update({"name": "realizable-heat-3d"})
            case["mesh"].update({"nx": 2, "ny": 2, "nz": 2})
            case["optimization"]["iterations"] = 1
            case_path = temporary / "heat-case.json"
            case_path.write_text(json.dumps(case))
            executable = temporary / "fake-topd2"
            executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, pathlib, shutil, sys\n"
                "if '--solid-heat-voxel-record' in sys.argv:\n"
                "  output = pathlib.Path(sys.argv[sys.argv.index('--solid-output') + 1])\n"
                "  output.write_text(json.dumps({'analysis': 'solid_only_heat_3d',"
                " 'retained_voxels': 4, 'thermal_compliance': 0.25,"
                " 'relative_heat_imbalance': 1e-12}))\n"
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
            self.assertTrue(Path(str(prefix) + ".stl").is_file())
            record = json.loads(
                Path(str(prefix) + ".realization.json").read_text()
            )
            self.assertEqual(record["geometry"]["attachment_added_voxel_count"], 4)
            self.assertEqual(record["attachments"][0]["kind"], "sink")
            self.assertTrue(Path(str(prefix) + ".reanalysis.json").is_file())
            reanalysis = json.loads(
                Path(str(prefix) + ".reanalysis.json").read_text()
            )
            self.assertEqual(reanalysis["analysis"], "solid_only_heat_3d")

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
