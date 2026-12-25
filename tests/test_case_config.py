import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import (CaseConfigError, heat_design_domain_identity,
                         load_case, optimizer_capabilities)


class CaseConfigTests(unittest.TestCase):
    def test_named_stress_and_displacement_3d(self):
        path = ROOT / "cases/elasticity-scoped-stress-displacement-3d.json"
        case = json.loads(path.read_text())
        resolved = load_case(path)
        self.assertEqual(resolved["stress_constraint_3d"]["load_case"], "compression")
        self.assertEqual(resolved["displacement_constraint_3d"]["load_case"], "transverse")
        for field, value in (("load_case", "missing"), ("region", [0., 1.]),
                             ("sampling", "state_solver_quadrature_points"),
                             ("ks_parameter", 0.)):
            with self.subTest(field=field):
                changed = json.loads(json.dumps(case))
                changed["constraints"][1][field] = value
                with self.assertRaises(CaseConfigError):
                    load_case(self.write_case(changed))

    def test_named_vector_traction_3d(self):
        path = ROOT / "cases/elasticity-compression-transverse-3d.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["load"]["cases"][0]["traction_vector"], [-1., 0., 0.])
        for vector in ([0., 0., 0.], [1., 0.], [1., None, 0.]):
            with self.subTest(vector=vector):
                case["load"]["cases"][0]["traction_vector"] = vector
                with self.assertRaisesRegex(CaseConfigError, "traction_vector"):
                    load_case(self.write_case(case))
        case["load"]["cases"][0]["traction_vector"] = [-1., 0., 0.]
        case["load"]["cases"][0]["vertical_traction"] = -1.
        with self.assertRaises(CaseConfigError):
            load_case(self.write_case(case))

    def test_named_displacement_constraint_3d(self):
        path = ROOT / "cases/elasticity-named-displacement-constraint-3d.json"
        case = json.loads(path.read_text())
        resolved = load_case(path)
        self.assertEqual(resolved["displacement_constraint_3d"]["load_case"], "offset")
        for value in (None, "missing"):
            with self.subTest(value=value):
                case["constraints"][0]["load_case"] = value
                with self.assertRaises(CaseConfigError):
                    load_case(self.write_case(case))

    def test_elasticity_oc_line_search_contract(self):
        path = ROOT / "cases/elasticity-projected-ramp-oc-line-search-32x16.json"
        case = json.loads(path.read_text())
        self.assertTrue(load_case(path)["optimization"]["oc_line_search"])
        case["optimization"]["penalty_continuation_iterations"] = 1
        with self.assertRaisesRegex(CaseConfigError, "OC line search"):
            load_case(self.write_case(case))

    def test_heat_oc_line_search_contract(self):
        path = ROOT / "cases/heat-projected-ramp-oc-line-search-16.json"
        case = json.loads(path.read_text())
        self.assertTrue(load_case(path)["optimization"]["oc_line_search"])
        for field, value in (("oc_line_search", "true"),
                             ("projection_beta_continuation_iterations", 1)):
            with self.subTest(field=field):
                changed = json.loads(json.dumps(case))
                changed["optimization"][field] = value
                with self.assertRaises(CaseConfigError):
                    load_case(self.write_case(changed))
        case["optimizer"] = "MMA"
        with self.assertRaisesRegex(CaseConfigError, "OC line search"):
            load_case(self.write_case(case))

    def test_two_field_oc_line_search_contract(self):
        for physics, size in (("elasticity", "32x16"), ("heat", "16x16")):
            with self.subTest(physics=physics):
                path = ROOT / f"cases/{physics}-two-field-simp-oc-search-{size}.json"
                case = json.loads(path.read_text())
                self.assertTrue(load_case(path)["optimization"]["oc_line_search"])
                case["optimization"]["design_filter"] = "one_field_sensitivity"
                with self.assertRaisesRegex(CaseConfigError, "OC line search"):
                    load_case(self.write_case(case))

    def test_3d_mma_line_search_contract(self):
        path = ROOT / "cases/c3-mma-line-search-3d-pilot.json"
        case = json.loads(path.read_text())
        self.assertTrue(load_case(path)["optimization"]["mma_line_search"])
        for field, value in (("mma_line_search", "true"),
                             ("spectral_gradient", True),
                             ("design_filter", "one_field_sensitivity")):
            changed = json.loads(json.dumps(case))
            changed["optimization"][field] = value
            with self.subTest(field=field), self.assertRaises(CaseConfigError):
                load_case(self.write_case(changed))

    def test_spectral_gradient_contract(self):
        for physics, size in (("elasticity", "80x40"), ("heat", "80x80")):
            path = ROOT / f"cases/{physics}-two-field-simp-spectral-search-{size}.json"
            case = json.loads(path.read_text())
            self.assertTrue(load_case(path)["optimization"]["spectral_gradient"])
            for field, value in (("spectral_gradient", "true"), ("oc_line_search", False),
                                 ("design_filter", "one_field_sensitivity")):
                with self.subTest(physics=physics, field=field):
                    changed = json.loads(json.dumps(case))
                    changed["optimization"][field] = value
                    with self.assertRaisesRegex(CaseConfigError, "spectral"):
                        load_case(self.write_case(changed))

    def test_until_converged_contract(self):
        path = ROOT / "cases/c3-projected-spectral-convergence-3d.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["optimization"]["iterations"], "until-converged")
        case["optimization"]["initial_design_file"] = None
        for field, value in (("spectral_gradient", False), ("change_tolerance", 0.)):
            with self.subTest(field=field):
                changed = json.loads(json.dumps(case))
                changed["optimization"][field] = value
                with self.assertRaises(CaseConfigError):
                    load_case(self.write_case(changed))

    def test_quasi_newton_search_contract(self):
        for physics, size in (("elasticity", "80x40"), ("heat", "80x80")):
            path = ROOT / f"cases/{physics}-two-field-simp-quasi-newton-search-{size}.json"
            case = json.loads(path.read_text())
            self.assertTrue(load_case(path)["optimization"]["spectral_quasi_newton"])
            for field, value in (("spectral_quasi_newton", "true"),
                                 ("spectral_gradient", False), ("spectral_density_metric", True)):
                with self.subTest(physics=physics, field=field):
                    changed = json.loads(json.dumps(case))
                    changed["optimization"][field] = value
                    with self.assertRaisesRegex(CaseConfigError, "spectral"):
                        load_case(self.write_case(changed))

    def test_3d_quasi_newton_search_contract(self):
        path = ROOT / "cases/prismatic-cantilever-3d-24-quasi-newton.json"
        case = json.loads(path.read_text())
        self.assertTrue(load_case(path)["optimization"]["spectral_quasi_newton"])
        for field, value in (("spectral_gradient", False), ("oc_line_search", False),
                             ("spectral_density_metric", True),
                             ("design_filter", "three_field_projected")):
            with self.subTest(field=field):
                changed = json.loads(json.dumps(case))
                changed["optimization"][field] = value
                with self.assertRaises(CaseConfigError):
                    load_case(self.write_case(changed))

    def test_design_dependent_heat_source_contract(self):
        path = ROOT / "cases/heat-burger-dirker-meyer-20.json"
        case = json.loads(path.read_text())
        self.assertTrue(load_case(path)["load"]["design_dependent_source"])
        for value in ("true", 1, None):
            with self.subTest(value=value):
                case["load"]["design_dependent_source"] = value
                with self.assertRaisesRegex(CaseConfigError, "design_dependent_source"):
                    load_case(self.write_case(case))
        case["load"]["design_dependent_source"] = True
        case["response"]["type"] = "thermal_compliance"
        with self.assertRaisesRegex(CaseConfigError, "design-dependent source"):
            load_case(self.write_case(case))

    def test_projected_bracket_stationarity_contract(self):
        path = ROOT / "cases/l-bracket-3d-maximum-principal-projected-kkt.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["optimization"]["stationarity_metric"],
                         "unit_step_projection")
        for metric, tolerance in (("unknown", .01), ("unit_step_projection", None)):
            with self.subTest(metric=metric, tolerance=tolerance):
                case["optimization"]["stationarity_metric"] = metric
                case["optimization"]["stationarity_tolerance"] = tolerance
                with self.assertRaisesRegex(CaseConfigError, "stationarity_metric"):
                    load_case(self.write_case(case))

    def test_bracket_3d_initial_design_path(self):
        path = ROOT / "cases/l-bracket-3d-maximum-principal-warm-40.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["optimization"]["initial_design_file"],
                         "l-bracket-3d-max-principal-stress-start.csv")
        for value in ("", "/tmp/design.csv", 42):
            with self.subTest(value=value):
                case["optimization"]["initial_design_file"] = value
                with self.assertRaisesRegex(CaseConfigError, "initial_design_file"):
                    load_case(self.write_case(case))

    def test_bracket_volume_bounds_3d(self):
        path = ROOT / "cases/volume-bound-l-bracket-3d.json"
        case = json.loads(path.read_text())
        self.assertAlmostEqual(load_case(path)["optimization"]["volume_fraction"], .35)
        for bounds in ([{"type": "volume", "upper_bound": .00001}],
                       [{"type": "volume_fraction", "upper_bound": 1.1}],
                       [{"type": "volume", "upper_bound": .04}] * 2):
            case["constraints"] = bounds
            with self.assertRaises(CaseConfigError):
                load_case(self.write_case(case))

    def test_structured_gmsh_volume_bounds(self):
        bracket = load_case(ROOT / "cases/volume-bound-l-bracket-2d.json")
        notched = load_case(ROOT / "cases/volume-bound-gmsh-notched-heat-2d.json")
        heat = load_case(ROOT / "cases/volume-bound-gmsh-heat-refined-2d.json")
        self.assertAlmostEqual(bracket["optimization"]["volume_fraction"], 0.3)
        self.assertAlmostEqual(notched["optimization"]["volume_fraction"], 0.3)
        self.assertAlmostEqual(heat["optimization"]["volume_fraction"], 0.35)

    def test_displacement_constraint_3d_validation(self):
        path = ROOT / "cases/displacement-magnitude-constraint-3d.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["displacement_constraint_3d"]["type"],
                         "displacement_magnitude")
        case["constraints"][0]["upper_bound"] = -1
        with self.assertRaisesRegex(CaseConfigError, "3D displacement constraint"):
            load_case(self.write_case(case))
        case["constraints"][0]["upper_bound"] = 1
        case["constraints"][0]["point"].pop("z")
        with self.assertRaisesRegex(CaseConfigError, "3D displacement constraint"):
            load_case(self.write_case(case))

    def test_displacement_objective_3d_validation(self):
        path = ROOT / "cases/displacement-projection-objective-3d.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["response"]["type"], "displacement_projection")
        self.assertEqual(load_case(ROOT / "cases/displacement-magnitude-objective-3d.json")
                         ["response"]["type"], "displacement_magnitude")
        for spec in ({"point": {"x": 0.5, "y": 0.5}, "direction": [1, 0, 0], "scale": 1},
                     {"point": {"x": 0.5, "y": 0.5, "z": 0.5}, "direction": [0, 0, 0], "scale": 1},
                     {"point": {"x": 0.5, "y": 0.5, "z": 0.5}, "direction": [1, 0, 0], "scale": 0}):
            with self.subTest(spec=spec):
                case["response"]["projection"] = spec
                with self.assertRaisesRegex(CaseConfigError, "response.projection"):
                    load_case(self.write_case(case))

    def test_displacement_magnitude_objective_validation(self):
        path = ROOT / "cases/elasticity-displacement-magnitude-objective-2d.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["response"]["type"], "displacement_magnitude")
        for magnitude in ({}, {"point": {"x": 2, "y": 0}, "scale": 1},
                          {"point": {"x": 0.5, "y": 0}, "scale": 0}):
            with self.subTest(magnitude=magnitude):
                case["response"]["magnitude"] = magnitude
                with self.assertRaisesRegex(CaseConfigError, "response.magnitude"):
                    load_case(self.write_case(case))

    def test_physical_volume_bounds(self):
        path = ROOT / "cases/volume-bound-elasticity-2d.json"
        case = json.loads(path.read_text())
        resolved = load_case(path)
        self.assertAlmostEqual(resolved["optimization"]["volume_fraction"], 0.3)
        self.assertEqual(resolved["constraints"], [])
        self.assertEqual(len(resolved["volume_constraints"]), 2)
        for bounds in (
            [{"type": "volume", "upper_bound": 0}],
            [{"type": "volume_fraction", "upper_bound": 1.1}],
            [{"type": "volume", "upper_bound": float("nan")}],
            [{"type": "volume", "upper_bound": 0.5}] * 2,
            [{"type": "volume", "upper_bound": 0.5, "scale": 1}],
        ):
            with self.subTest(bounds=bounds):
                case["constraints"] = bounds
                with self.assertRaises(CaseConfigError):
                    load_case(self.write_case(case))

    def test_regional_total_volume_bounds(self):
        path = ROOT / "cases/volume-bound-regional-elasticity-2d.json"
        case = json.loads(path.read_text())
        resolved = load_case(path)
        self.assertAlmostEqual(resolved["optimization"]["volume_fraction"],
                               (0.72 - 0.25) / 1.625)
        case["constraints"] = [{"type": "total_volume", "upper_bound": 0.1}]
        with self.assertRaises(CaseConfigError):
            load_case(self.write_case(case))

    def test_displacement_magnitude_validation(self):
        path = ROOT / "cases/elasticity-displacement-magnitude-2d.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["constraints"][0]["type"], "displacement_magnitude")
        case["constraints"][0]["upper_bound"] = -1
        with self.assertRaisesRegex(CaseConfigError, "nonnegative"):
            load_case(self.write_case(case))
        case["constraints"][0]["upper_bound"] = 1
        case["constraints"][0]["direction"] = [1, 0]
        with self.assertRaisesRegex(CaseConfigError, "must contain exactly"):
            load_case(self.write_case(case))

    def test_matrix_free_displacement_operators(self):
        for fixture in ("objective-portable-cg", "constraint-portable-cg",
                        "magnitude-objective-2d", "magnitude-2d"):
            case = json.loads((ROOT / f"cases/elasticity-displacement-{fixture}.json").read_text())
            case.update(operator_representation="matrix_free_cpu", linear_solver="CGMG")
            load_case(self.write_case(case))
            case["discretization"] = {"polynomial_degree": 2}
            with self.assertRaisesRegex(CaseConfigError, "Q1-only"):
                load_case(self.write_case(case))
            case.update(operator_representation="matrix_free", linear_solver="CGJacobi")
            load_case(self.write_case(case))

    def test_displacement_objective_validation(self):
        path = ROOT / "cases/elasticity-displacement-objective-2d.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["response"]["type"], "displacement_projection")
        for projection in ({}, {"point": {"x": 2, "y": 0}, "direction": [0, 1], "scale": 1},
                           {"point": {"x": 1, "y": 0}, "direction": [0, 0], "scale": 1},
                           {"point": {"x": 1, "y": 0}, "direction": [0, 1], "scale": 0}):
            with self.subTest(projection=projection):
                case["response"]["projection"] = projection
                with self.assertRaisesRegex(CaseConfigError, "response.projection"):
                    load_case(self.write_case(case))

    def test_3d_heat_flux_area_and_scope(self):
        for name in ("heat-boundary-flux-3d", "heat-case-boundary-flux-3d"):
            path = ROOT / f"cases/{name}.json"
            self.assertEqual(load_case(path)["dimension"], 3)
            case = json.loads(path.read_text())
            load = case["load"].get("cases", [case["load"]])[0]
            # V = 2.25, A_z = 3. A flux of -0.75 exactly cancels the source.
            for bad in ({"x_min": 1}, {"z_min": -.75}, {"z_max": 0},
                        {"z_max": float("inf")}, {"foo": 1}):
                load["boundary_fluxes"] = bad
                with self.subTest(name=name, bad=bad), self.assertRaises(CaseConfigError):
                    load_case(self.write_case(case))
            load["boundary_fluxes"] = {"z_max": -.74}
            load_case(self.write_case(case))
            case["operator_representation"] = "matrix_free"
            with self.assertRaisesRegex(CaseConfigError, "boundary_fluxes"):
                load_case(self.write_case(case))

    def test_named_heat_boundary_flux_validation(self):
        path = ROOT / "cases/heat-case-boundary-flux-2d.json"
        case = json.loads(path.read_text())
        self.assertEqual(len(load_case(path)["load"]["cases"]), 2)
        for fluxes in ({"x_min": 1}, {"x_max": 0}, {"y_min": float("nan")},
                       {"x_max": -2}):
            with self.subTest(fluxes=fluxes):
                case["load"]["cases"][0]["boundary_fluxes"] = fluxes
                with self.assertRaisesRegex(CaseConfigError, "boundary_fluxes|positive net heat"):
                    load_case(self.write_case(case))

    def test_generated_heat_boundary_flux_validation(self):
        path = ROOT / "cases/heat-boundary-flux-2d.json"
        case = json.loads(path.read_text())
        self.assertEqual(load_case(path)["load"]["boundary_fluxes"], {"x_max": 0.5})
        for fluxes in ({"x_min": 1}, {"x_max": 0}, {"y_max": float("inf")}, []):
            with self.subTest(fluxes=fluxes):
                case["load"]["boundary_fluxes"] = fluxes
                with self.assertRaisesRegex(CaseConfigError, "boundary.fluxes"):
                    load_case(self.write_case(case))
        case["load"]["boundary_fluxes"] = {"x_max": -2}
        with self.assertRaisesRegex(CaseConfigError, "positive"):
            load_case(self.write_case(case))

    @staticmethod
    def displacement_constraint_case():
        return {
            "name": "cantilever-displacement-projection",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "formulation": "NAND",
            "dimension": 2,
            "optimizer": "MMA",
            "constraints": [{
                "type": "displacement_projection",
                "upper_bound": 0.05,
                "scale": 0.05,
                "point": {"x": 1.0, "y": 0.5},
                "direction": [0.0, -1.0],
            }],
        }

    def write_case(self, data):
        handle = tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False)
        json.dump(data, handle)
        handle.close()
        self.addCleanup(Path(handle.name).unlink, missing_ok=True)
        return Path(handle.name)

    def write_case_in_cases_directory(self, data):
        handle = tempfile.NamedTemporaryFile(
            mode="w", suffix=".json", dir=ROOT / "cases", delete=False
        )
        json.dump(data, handle)
        handle.close()
        path = Path(handle.name)
        self.addCleanup(path.unlink, missing_ok=True)
        return path

    def write_csv_in_cases_directory(self, content):
        handle = tempfile.NamedTemporaryFile(
            mode="w", suffix=".csv", dir=ROOT / "cases", delete=False
        )
        handle.write(content)
        handle.close()
        path = Path(handle.name)
        self.addCleanup(path.unlink, missing_ok=True)
        return path

    def test_accepts_sampled_implicit_heat_reference_case(self):
        case = load_case(ROOT / "cases/implicit-ellipse-heat-reference.json")
        self.assertEqual(case["run_mode"], "fixed_density_reference")
        self.assertEqual(case["physics"], "heat")
        self.assertEqual(case["benchmark"], "implicit_heat_reference")
        self.assertEqual(case["mesh"]["effective_subdivisions"], [32, 28])
        self.assertEqual(case["mesh"]["active_cell_count"], 896)
        self.assertEqual(case["mesh"]["origin"], [-1.2, -1.1])
        self.assertAlmostEqual(case["mesh"]["width"], 2.5)
        self.assertEqual(case["implicit_heat_reference"]["density"], 0.65)

    def test_rejects_sampled_implicit_heat_reference_bad_sample_inputs(self):
        base = json.loads(
            (ROOT / "cases/implicit-ellipse-heat-reference.json").read_text()
        )
        bad_dimensions = json.loads(json.dumps(base))
        bad_dimensions["mesh"]["nx"] -= 1
        with self.assertRaisesRegex(CaseConfigError, "must have mesh.ny rows"):
            load_case(self.write_case_in_cases_directory(bad_dimensions))

        missing_file = json.loads(json.dumps(base))
        missing_file["mesh"]["samples_file"] = "missing-levelset.csv"
        with self.assertRaisesRegex(CaseConfigError, "cannot read sampled_level_set"):
            load_case(self.write_case_in_cases_directory(missing_file))

        nonfinite = self.write_csv_in_cases_directory(
            "0,nan\n0,1\n"
        )
        bad_values = json.loads(json.dumps(base))
        bad_values["mesh"].update({
            "nx": 2, "ny": 2,
            "bounds": [-1.0, 1.0, -1.0, 1.0],
            "samples_file": nonfinite.name,
        })
        with self.assertRaisesRegex(CaseConfigError, "values must all be finite"):
            load_case(self.write_case_in_cases_directory(bad_values))

    def test_rejects_unsupported_sampled_implicit_heat_reference_modes(self):
        base = json.loads(
            (ROOT / "cases/implicit-ellipse-heat-reference.json").read_text()
        )
        cuda = json.loads(json.dumps(base))
        cuda["backend"] = "cuda"
        with self.assertRaisesRegex(CaseConfigError, "requires backend=serial"):
            load_case(self.write_case_in_cases_directory(cuda))

        density_output = json.loads(json.dumps(base))
        density_output["outputs"]["density_field"] = "final"
        with self.assertRaisesRegex(CaseConfigError, "does not write a density field"):
            load_case(self.write_case_in_cases_directory(density_output))

    def test_validates_sampled_heat_reference_box_boundary_tags(self):
        base = json.loads(
            (ROOT / "cases/implicit-ellipse-heat-reference.json").read_text()
        )
        selected = json.loads(json.dumps(base))
        selected["implicit_heat_reference"]["dirichlet_box_boundary_tags"] = [10, 13]
        resolved = load_case(self.write_case_in_cases_directory(selected))
        self.assertEqual(
            resolved["implicit_heat_reference"]["dirichlet_box_boundary_tags"],
            [10, 13],
        )

        duplicate = json.loads(json.dumps(base))
        duplicate["implicit_heat_reference"]["dirichlet_box_boundary_tags"] = [10, 10]
        with self.assertRaisesRegex(CaseConfigError, "must not contain duplicates"):
            load_case(self.write_case_in_cases_directory(duplicate))

        invalid = json.loads(json.dumps(base))
        invalid["implicit_heat_reference"]["dirichlet_box_boundary_tags"] = [14]
        with self.assertRaisesRegex(CaseConfigError, "canonical tags"):
            load_case(self.write_case_in_cases_directory(invalid))

    def test_accepts_positive_sampled_heat_reference_source(self):
        base = json.loads(
            (ROOT / "cases/implicit-ellipse-heat-reference.json").read_text()
        )
        base["implicit_heat_reference"]["source"] = 2.0
        resolved = load_case(self.write_case_in_cases_directory(base))
        self.assertEqual(resolved["implicit_heat_reference"]["source"], 2.0)

        invalid = json.loads(json.dumps(base))
        invalid["implicit_heat_reference"]["source"] = 0.0
        with self.assertRaisesRegex(CaseConfigError, "source must be positive"):
            load_case(self.write_case_in_cases_directory(invalid))

    def test_validates_sampled_heat_source_grid(self):
        base = json.loads(
            (ROOT / "cases/implicit-ellipse-heat-reference.json").read_text()
        )
        source = self.write_csv_in_cases_directory(
            "\n".join(",".join(["2.0"] * 33) for _ in range(29)) + "\n"
        )
        base["implicit_heat_reference"]["source_samples_file"] = source.name
        resolved = load_case(self.write_case_in_cases_directory(base))
        self.assertEqual(
            resolved["implicit_heat_reference"]["source_samples_file"],
            source.name,
        )

        bad_shape_file = self.write_csv_in_cases_directory("1,1\n1,1\n")
        bad_shape = json.loads(json.dumps(base))
        bad_shape["implicit_heat_reference"]["source_samples_file"] = (
            bad_shape_file.name
        )
        with self.assertRaisesRegex(CaseConfigError, "source CSV must have"):
            load_case(self.write_case_in_cases_directory(bad_shape))

        negative_file = self.write_csv_in_cases_directory(
            "\n".join(",".join(["0"] * 32 + ["-1"]) for _ in range(29)) + "\n"
        )
        negative = json.loads(json.dumps(base))
        negative["implicit_heat_reference"]["source_samples_file"] = (
            negative_file.name
        )
        with self.assertRaisesRegex(CaseConfigError, "finite and nonnegative"):
            load_case(self.write_case_in_cases_directory(negative))

    def test_validates_sampled_heat_reference_box_boundary_values(self):
        base = json.loads(
            (ROOT / "cases/implicit-ellipse-heat-reference.json").read_text()
        )
        selected = json.loads(json.dumps(base))
        selected["implicit_heat_reference"]["dirichlet_box_boundary_tags"] = [10, 13]
        selected["implicit_heat_reference"]["dirichlet_box_boundary_values"] = {
            "10": 1.25, "13": -0.5
        }
        resolved = load_case(self.write_case_in_cases_directory(selected))
        self.assertEqual(
            resolved["implicit_heat_reference"]["dirichlet_box_boundary_values"],
            {"10": 1.25, "13": -0.5},
        )

        unselected = json.loads(json.dumps(selected))
        unselected["implicit_heat_reference"]["dirichlet_box_boundary_values"] = {
            "11": 1.0
        }
        with self.assertRaisesRegex(CaseConfigError, "also appear in dirichlet_box_boundary_tags"):
            load_case(self.write_case_in_cases_directory(unselected))

        noncanonical = json.loads(json.dumps(selected))
        noncanonical["implicit_heat_reference"]["dirichlet_box_boundary_values"] = {
            "010": 1.0
        }
        with self.assertRaisesRegex(CaseConfigError, "canonical tags"):
            load_case(self.write_case_in_cases_directory(noncanonical))

        nonfinite = json.loads(json.dumps(selected))
        nonfinite["implicit_heat_reference"]["dirichlet_box_boundary_values"] = {
            "10": float("nan")
        }
        with self.assertRaisesRegex(CaseConfigError, "10 must be finite"):
            load_case(self.write_case_in_cases_directory(nonfinite))

    def test_validates_sampled_heat_exterior_temperature_grids(self):
        base = json.loads(
            (ROOT / "cases/implicit-ellipse-heat-reference.json").read_text()
        )
        reference = base["implicit_heat_reference"]
        reference["dirichlet_box_boundary_tags"] = [10]
        reference["dirichlet_box_boundary_values"] = {}
        grid = self.write_csv_in_cases_directory(
            "\n".join(
                ",".join(str(i / 32 - 0.5) for i in range(33))
                for _ in range(29)
            ) + "\n"
        )
        reference["dirichlet_box_boundary_samples_files"] = {"10": grid.name}
        resolved = load_case(self.write_case_in_cases_directory(base))
        self.assertEqual(
            resolved["implicit_heat_reference"][
                "dirichlet_box_boundary_samples_files"],
            {"10": grid.name},
        )

        overlap = json.loads(json.dumps(base))
        overlap["implicit_heat_reference"]["dirichlet_box_boundary_values"] = {
            "10": 1.0
        }
        with self.assertRaisesRegex(CaseConfigError, "cannot also appear"):
            load_case(self.write_case_in_cases_directory(overlap))

        unselected = json.loads(json.dumps(base))
        unselected["implicit_heat_reference"][
            "dirichlet_box_boundary_samples_files"] = {"11": grid.name}
        with self.assertRaisesRegex(CaseConfigError, "also appear in dirichlet_box_boundary_tags"):
            load_case(self.write_case_in_cases_directory(unselected))

        wrong_shape_file = self.write_csv_in_cases_directory("1,2\n3,4\n")
        wrong_shape = json.loads(json.dumps(base))
        wrong_shape["implicit_heat_reference"][
            "dirichlet_box_boundary_samples_files"] = {
                "10": wrong_shape_file.name
            }
        with self.assertRaisesRegex(CaseConfigError, "tag 10 must have"):
            load_case(self.write_case_in_cases_directory(wrong_shape))

        nonfinite_file = self.write_csv_in_cases_directory(
            "\n".join(",".join(["0"] * 32 + ["nan"]) for _ in range(29)) + "\n"
        )
        nonfinite = json.loads(json.dumps(base))
        nonfinite["implicit_heat_reference"][
            "dirichlet_box_boundary_samples_files"] = {
                "10": nonfinite_file.name
            }
        with self.assertRaisesRegex(CaseConfigError, "tag 10 must be finite"):
            load_case(self.write_case_in_cases_directory(nonfinite))

    def test_named_heat_materials_validate(self):
        data = json.loads((ROOT / "cases" / "heat-domain-regions-2d.json").read_text())
        data["material_table"] = {"copper": {"thermal_conductivity": 4.0}}
        data["domain_regions"][0]["material"] = "copper"
        resolved = load_case(self.write_case_in_cases_directory(data))
        self.assertEqual(resolved["domain_regions"][0]["material"], "copper")
        for invalid in ("missing", None):
            data["domain_regions"][0]["material"] = invalid
            with self.assertRaisesRegex(CaseConfigError, "region material"):
                load_case(self.write_case_in_cases_directory(data))
        data["domain_regions"][0]["material"] = "copper"
        data["domain_regions"][1]["material"] = "copper"
        with self.assertRaisesRegex(CaseConfigError, "region material"):
            load_case(self.write_case_in_cases_directory(data))
        del data["domain_regions"][1]["material"]
        data["material_table"]["copper"]["thermal_conductivity"] = -1
        with self.assertRaisesRegex(CaseConfigError, "material_table entries"):
            load_case(self.write_case_in_cases_directory(data))

    def test_variable_poisson_requires_assembled_2d_elasticity(self):
        data = json.loads((ROOT / "cases" / "elasticity-named-materials-2d.json").read_text())
        resolved = load_case(self.write_case_in_cases_directory(data))
        self.assertEqual(resolved["material_table"]["core"]["young_modulus"], 4.0)
        data["material_table"]["core"]["poisson_ratio"] = 0.25
        resolved = load_case(self.write_case_in_cases_directory(data))
        self.assertEqual(resolved["material_table"]["core"]["poisson_ratio"], 0.25)
        data["operator_representation"] = "matrix_free_portable"
        data["linear_solver"] = "CGJacobi"
        load_case(self.write_case_in_cases_directory(data))
        data["operator_representation"] = "matrix_free_cpu"
        with self.assertRaisesRegex(CaseConfigError, "variable Poisson ratios require assembled or portable"):
            load_case(self.write_case_in_cases_directory(data))
        data["operator_representation"] = "assembled"
        data["material_table"]["core"]["poisson_ratio"] = 0.5
        with self.assertRaisesRegex(CaseConfigError, "poisson_ratio must lie"):
            load_case(self.write_case_in_cases_directory(data))

    def test_variable_poisson_3d_requires_assembled_operator(self):
        data = json.loads((ROOT / "cases" / "elasticity-variable-poisson-3d.json").read_text())
        resolved = load_case(self.write_case_in_cases_directory(data))
        self.assertEqual(resolved["material_table"]["core"]["poisson_ratio"], 0.4)
        data["realization"] = {"enabled": False}
        data["operator_representation"] = "matrix_free_portable"
        data["linear_solver"] = "CGJacobi"
        load_case(self.write_case_in_cases_directory(data))
        data["operator_representation"] = "matrix_free_cpu"
        with self.assertRaisesRegex(CaseConfigError, "variable Poisson ratios require assembled or portable"):
            load_case(self.write_case_in_cases_directory(data))

    def test_generated_elasticity_rejects_unsupported_plane_stress(self):
        data = json.loads((ROOT / "cases" / "elasticity-single-load-cantilever-reference-2d.json").read_text())
        data["discretization"] = {"kinematics": "plane_stress"}
        with self.assertRaisesRegex(CaseConfigError, "generated 2D elasticity currently supports plane_strain only"):
            load_case(self.write_case_in_cases_directory(data))

    def test_accepts_true_notch_gmsh_l_bracket_case(self):
        case_path = ROOT / "cases" / "l-bracket-40x40.json"
        resolved = load_case(case_path)
        mesh = resolved["mesh"]
        self.assertEqual(resolved["benchmark"], "l_bracket")
        self.assertEqual(resolved["discretization"]["kinematics"], "plane_stress")
        self.assertEqual(mesh["gmsh_clamp_boundary_id"], 1)
        self.assertEqual(mesh["gmsh_load_boundary_id"], 2)
        self.assertEqual(mesh["clamp_group"], "TopSupport")
        self.assertEqual(mesh["load_group"], "InnerLoad")
        self.assertEqual(mesh["active_cell_count"], 1024)
        self.assertEqual(mesh["active_cell_order"], "deal.II active_cell_index")
        self.assertEqual(len(mesh["active_cells_xy"]), 1024)
        self.assertAlmostEqual(mesh["active_domain_measure"], 0.64)
        self.assertEqual(mesh["bounding_grid_subdivisions"], [40, 40])
        self.assertEqual(mesh["effective_subdivisions"], [40, 40])

    def test_gmsh_l_bracket_stress_constraint(self):
        data = json.loads((ROOT / "cases" / "l-bracket-20x20-ks-stress.json").read_text())
        resolved = load_case(self.write_case_in_cases_directory(data))
        self.assertEqual(resolved["constraints"][0]["type"],
                         "ks_maximum_von_mises_stress")
        self.assertEqual(resolved["constraints"][0]["aggregation"],
                         "volume_normalized_log_mean_exp")
        invalid_aggregation = json.loads(json.dumps(data))
        invalid_aggregation["constraints"][0]["aggregation"] = "unknown"
        with self.assertRaisesRegex(CaseConfigError, "requires a supported aggregation"):
            load_case(self.write_case_in_cases_directory(invalid_aggregation))
        data["discretization"]["kinematics"] = "plane_strain"
        with self.assertRaises(CaseConfigError):
            load_case(self.write_case_in_cases_directory(data))
        data["discretization"]["kinematics"] = "plane_stress"
        data["constraints"][0]["upper_bound"] = 0
        with self.assertRaisesRegex(CaseConfigError, "upper_bound must be positive"):
            load_case(self.write_case_in_cases_directory(data))

    def test_gmsh_l_bracket_portable_operator(self):
        data = json.loads((ROOT / "cases" / "l-bracket-20x20-portable-ks-stress.json").read_text())
        resolved = load_case(self.write_case_in_cases_directory(data))
        self.assertEqual(resolved["operator_representation"], "matrix_free")
        self.assertEqual(resolved["linear_solver"], "CGJacobi")
        data["linear_solver"] = "SparseDirectUMFPACK"
        with self.assertRaises(CaseConfigError):
            load_case(self.write_case_in_cases_directory(data))

    def test_accepts_gmsh_l_bracket_realization_from_named_boundary_groups(self):
        data = json.loads((ROOT / "cases" / "l-bracket-40x40.json").read_text())
        data["realization"]["enabled"] = True
        resolved = load_case(self.write_case_in_cases_directory(data))
        mesh = resolved["mesh"]
        groups = {group["name"]: group for group in mesh["gmsh_boundary_groups"]}
        self.assertEqual(len(groups["TopSupport"]["active_cells_xy"]), 16)
        self.assertEqual(len(groups["InnerLoad"]["active_cells_xy"]), 2)
        self.assertEqual(resolved["realization"]["attachments"], [])

    def test_l_bracket_rejects_unsupported_input_combinations(self):
        base = json.loads((ROOT / "cases" / "l-bracket-40x40.json").read_text())
        cases = []
        case = json.loads(json.dumps(base))
        case["mesh"]["load_group"] = "MissingLoad"
        cases.append((case, "boundary group\\(s\\) not found"))
        case = json.loads(json.dumps(base))
        case["optimizer"] = "OC"
        cases.append((case, "currently requires 2D Q1 plane elasticity"))
        case = json.loads(json.dumps(base))
        case["optimization"]["design_filter"] = "one_field_sensitivity"
        cases.append((case, "currently requires 2D Q1 plane elasticity"))
        case = json.loads(json.dumps(base))
        case["discretization"]["kinematics"] = "plane"
        cases.append((case, "kinematics for 2D elasticity"))
        case = json.loads(json.dumps(base))
        case["load"]["vertical_resultant"] = 0.0
        cases.append((case, "vertical_resultant must be finite and negative"))
        for data, message in cases:
            with self.subTest(message=message):
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case_in_cases_directory(data))

    def test_gmsh_l_bracket_realization_rejects_custom_boundary_attachments(self):
        data = json.loads((ROOT / "cases" / "l-bracket-40x40.json").read_text())
        data["realization"]["enabled"] = True
        data["realization"]["attachments"] = [{
            "name": "load",
            "kind": "load",
            "side": "right",
            "start": 0,
            "end": 0,
        }]
        with self.assertRaisesRegex(CaseConfigError, "derives support and load"):
            load_case(self.write_case_in_cases_directory(data))

    def test_accepts_and_normalizes_2d_elasticity_displacement_projection(self):
        data = self.displacement_constraint_case()
        data["constraints"][0]["direction"] = [3.0, 4.0]
        resolved = load_case(self.write_case(data))
        constraint = resolved["constraints"][0]
        self.assertEqual(constraint["type"], "displacement_projection")
        self.assertEqual(constraint["point"], {"x": 1.0, "y": 0.5})
        self.assertEqual(constraint["direction"], [0.6, 0.8])
        from case_config import optimizer_capabilities
        self.assertIn("displacement_projection",
                      optimizer_capabilities("MMA")["constraint_kinds"])

    def test_combined_elasticity_response_constraints(self):
        case = json.loads((ROOT / "cases/elasticity-multiple-constraints-2d.json").read_text())
        self.assertEqual(len(load_case(self.write_case(case))["constraints"]), 2)
        case["constraints"].reverse()
        self.assertEqual(len(load_case(self.write_case(case))["constraints"]), 2)
        displacement = case["constraints"][1].copy()
        case["constraints"][1] = case["constraints"][0].copy()
        self.assertEqual(len(load_case(self.write_case(case))["constraints"]), 2)
        case["constraints"] = [displacement, displacement.copy()]
        with self.assertRaises(CaseConfigError):
            load_case(self.write_case(case))

    def test_rejects_invalid_displacement_projection_inputs(self):
        cases = []
        case = self.displacement_constraint_case()
        case["constraints"][0]["point"]["x"] = 1.01
        cases.append((case, "point.x"))
        case = self.displacement_constraint_case()
        case["constraints"][0]["direction"] = [0.0, 0.0]
        cases.append((case, "direction must be nonzero"))
        case = self.displacement_constraint_case()
        case["constraints"][0]["direction"] = [float("nan"), 1.0]
        cases.append((case, "direction must contain two finite components"))
        case = self.displacement_constraint_case()
        case["constraints"][0]["scale"] = 0.0
        cases.append((case, "scale must be positive"))
        case = self.displacement_constraint_case()
        case["constraints"].append(dict(case["constraints"][0]))
        cases.append((case, "exactly one inequality"))
        case = self.displacement_constraint_case()
        case["optimizer"] = "GCMMA"
        cases.append((case, "GCMMA currently supports only the volume inequality"))
        case = self.displacement_constraint_case()
        case["optimizer"] = "BESO"
        cases.append((case, "BESO variants currently require"))
        case = self.displacement_constraint_case()
        case["formulation"] = "SAND"
        cases.append((case, "does not support formulation=SAND"))
        case = self.displacement_constraint_case()
        case["physics"] = "heat"
        case["benchmark"] = "volume_to_sink"
        case["response"] = {"type": "thermal_compliance"}
        cases.append((case, "displacement_projection requires a 2D NAND elasticity"))
        case = self.displacement_constraint_case()
        case["dimension"] = 3
        case["mesh"] = {"type": "generated_box", "nx": 4, "ny": 3,
                        "nz": 2, "width": 2.0, "height": 1.0,
                        "depth": 1.0}
        cases.append((case, "invalid 3D displacement constraint point"))
        case = self.displacement_constraint_case()
        case["optimization"] = {"design_filter": "identity"}
        cases.append((case, "requires the density-weighted two_field_density filter"))
        for data, message in cases:
            with self.subTest(message=message):
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case(data))

    def test_weighted_displacement_and_stress_constraints(self):
        data = json.loads((ROOT / "cases/elasticity-weighted-response-constraints-2d.json").read_text())
        resolved = load_case(self.write_case(data))
        self.assertEqual(len(resolved["load"]["cases"]), 2)
        self.assertEqual(len(resolved["constraints"]), 2)
        for index in range(2):
            missing_scope = json.loads(json.dumps(data))
            del missing_scope["constraints"][index]["load_aggregation"]
            with self.subTest(index=index), self.assertRaisesRegex(
                    CaseConfigError, "explicit load_case or load_aggregation"):
                load_case(self.write_case(missing_scope))
        data["load"]["aggregation"] = "worst_case"
        load_case(self.write_case(data))
        del data["constraints"][0]["load_aggregation"]
        with self.assertRaisesRegex(CaseConfigError, "explicit load_case or load_aggregation"):
            load_case(self.write_case(data))

    def test_named_load_explanations(self):
        from case_explanation import explain_model
        case = load_case(ROOT / "cases/elasticity-scoped-response-constraints-2d.json")
        a, b = explain_model(case)["physical_geometry"]["loads"]
        self.assertEqual([a["objective_coefficient"], b["objective_coefficient"]], [1, 0])
        self.assertEqual([v["type"] for v in a["response_limits"]], ["ks_maximum_von_mises_stress"])
        self.assertEqual([v["type"] for v in b["response_limits"]], ["displacement_magnitude"])
        heat = load_case(ROOT / "cases/heat-case-boundary-flux-3d.json")
        bottom, top = explain_model(heat)["physical_geometry"]["loads"]
        self.assertAlmostEqual(sum(bottom["boundary_heat_input"].values()), 1.5)
        self.assertAlmostEqual(sum(top["boundary_heat_input"].values()), .6825)

    def test_independent_support_faces(self):
        from case_explanation import explain_model
        path = ROOT / "cases/elasticity-native-ab-2d.json"
        a, b = explain_model(load_case(path))["physical_geometry"]["loads"]
        self.assertEqual([a["clamp_face"], b["clamp_face"]], ["left", "bottom"])
        self.assertEqual([a["traction_face"], b["traction_face"]], ["right", "top"])
        self.assertEqual(a["traction_ranges"], {"y": [.25, .75]})
        self.assertEqual(b["traction_ranges"], {"x": [.5, 1.5]})
        self.assertEqual(b["traction_vector"], [1., 0.])
        for key, value in [("support", "top"), ("side", "invalid"), ("vector", [0, 0]),
                           ("vector", [1]), ("range", [.8, .2]), ("range", [-1., .4])]:
            data = json.loads(path.read_text())
            b = data["load"]["cases"][1]
            (b if key == "support" else b["traction"])[key] = value
            with self.subTest(key=key, value=value), self.assertRaises(CaseConfigError):
                load_case(self.write_case(data))

    def test_regional_stress_sampling(self):
        path = ROOT / "cases/elasticity-native-ab-2d.json"
        for key, value in [("sampling", "nodal"), ("region", []), ("region", [.6, .4, 0, 1]),
                           ("region", [0, 1, None, .75]), ("region", [0, 1, 0, .12]),
                           ("region", [0., .05, 0., 1.])]:
            data = json.loads(path.read_text())
            data["constraints"][1][key] = value
            with self.subTest(key=key, value=value), self.assertRaisesRegex(CaseConfigError, key):
                load_case(self.write_case(data))
        data["mesh"]["refinement_level"] = 1
        load_case(self.write_case(data))
        data["constraints"][1].update(region=[.03125, .05, 0., 1.],
                                      sampling="state_solver_quadrature_points")
        load_case(self.write_case(data))

    def test_named_and_worst_case_elasticity_limits(self):
        case = json.loads((ROOT / "cases/elasticity-scoped-response-constraints-2d.json").read_text())
        load_case(self.write_case(case))
        for name in ("absent", "", None, []):
            case["load"]["objective_case"] = name
            with self.subTest(name=name), self.assertRaisesRegex(CaseConfigError, "objective_case"):
                load_case(self.write_case(case))
        case["load"]["objective_case"] = "upper"
        for name in ("absent", "", None, []):
            case["constraints"][0]["load_case"] = name
            with self.subTest(name=name), self.assertRaisesRegex(CaseConfigError, "load_case"):
                load_case(self.write_case(case))
        case = json.loads((ROOT / "cases/elasticity-worst-response-constraints-2d.json").read_text())
        case["load"]["aggregation"] = "worst_case"
        load_case(self.write_case(case))
        case["constraints"][0]["load_aggregation"] = "weighted_sum"
        load_case(self.write_case(case))
        case["constraints"][0]["load_case"] = "upper"
        with self.assertRaisesRegex(CaseConfigError, "cannot be combined"):
            load_case(self.write_case(case))
        del case["constraints"][0]["load_case"]
        case["constraints"][0]["load_aggregation"] = "sum"
        with self.assertRaisesRegex(CaseConfigError, "load_aggregation"):
            load_case(self.write_case(case))

    def test_unweighted_named_compression_and_transverse(self):
        path = ROOT / "cases/elasticity-compression-transverse-scoped-2d.json"
        data = json.loads(path.read_text())
        resolved = load_case(path)
        self.assertTrue(all("weight" not in load for load in resolved["load"]["cases"]))
        self.assertEqual([c["load_case"] for c in resolved["constraints"]],
                         ["transverse", "compression"])
        data["load"]["cases"][0]["weight"] = .5
        with self.assertRaisesRegex(CaseConfigError, "weights"):
            load_case(self.write_case(data))
        del data["load"]["cases"][0]["weight"]
        del data["constraints"][0]["load_case"]
        data["constraints"][0]["load_aggregation"] = "weighted_sum"
        with self.assertRaisesRegex(CaseConfigError, "weights"):
            load_case(self.write_case(data))

    def test_rejects_mean_temperature_as_an_elasticity_constraint(self):
        data = self.displacement_constraint_case()
        data["constraints"] = [{
            "type": "mean_temperature",
            "upper_bound": 1.0,
            "scale": 1.0,
            "region": {"name": "probe", "x_min": 0.0, "x_max": 1.0,
                       "y_min": 0.0, "y_max": 1.0},
        }]
        with self.assertRaisesRegex(
                CaseConfigError,
                "elasticity constraints currently support only displacement_projection"):
            load_case(self.write_case(data))

    def test_rejects_displacement_constraint_with_domain_regions(self):
        data = self.displacement_constraint_case()
        data["domain_regions"] = [{"name": "passive", "role": "nondesign_solid",
                                   "bounds": {"x": [0.0, 0.1],
                                              "y": [0.0, 1.0]}}]
        with self.assertRaisesRegex(CaseConfigError,
                                    "displacement constraints do not support domain_regions"):
            load_case(self.write_case(data))

    def test_imported_gmsh_heat_resolves_physical_cell_roles(self):
        case = load_case(ROOT / "cases" / "heat-gmsh-domain-regions-2d.json")
        self.assertEqual(case["mesh"]["type"], "gmsh")
        self.assertEqual(case["mesh"]["effective_subdivisions"], [3, 2])
        self.assertEqual(case["mesh"]["domain_role_codes_yx"],
                         [0, 1, 2, 2, 0, 1])
        self.assertEqual(case["mesh"]["gmsh_boundary_remapping"],
                         [[3, 2], [2, 3], [1, 4], [4, 1]])

    def test_imported_l_shaped_heat_marks_removed_cells_as_void(self):
        case = load_case(ROOT / "cases" / "heat-l-shaped-32x32.json")
        roles = case["mesh"]["domain_role_codes_yx"]
        self.assertEqual(case["mesh"]["effective_subdivisions"], [32, 32])
        self.assertEqual(roles.count(0), 32 * 32 - 16 * 16)
        self.assertEqual(roles.count(2), 16 * 16)
        self.assertEqual(case["mesh"]["gmsh_boundary_remapping"],
                         [[3, 1], [2, 2], [1, 4]])
        self.assertEqual(case["mesh"]["gmsh_boundary_fluxes"], [[2, 100.0]])
        self.assertEqual(case["load"]["heat_source"], 0.0)

    def test_rejects_boundary_fluxes_on_generated_heat_meshes(self):
        data = json.loads((ROOT / "cases" / "minimal-heat.json").read_text())
        data["mesh"]["physical_boundary_fluxes"] = {"Right": 100.0}
        with self.assertRaisesRegex(CaseConfigError,
                                    "physical_boundary_fluxes require mesh.type=gmsh"):
            load_case(self.write_case_in_cases_directory(data))

    def test_imported_gmsh_heat_material_groups(self):
        case = load_case(ROOT / "cases/heat-gmsh-materials-2d.json")
        regions = case["mesh"]["gmsh_material_regions"]
        self.assertEqual({r["material"] for r in regions}, {"core", "support"})
        self.assertEqual(len(regions), 4)
        self.assertTrue(all(r["role"] != "nondesign_void" for r in regions))

    def test_gmsh_heat_flux_cannot_reuse_sink_or_insulated_boundary_id(self):
        data = json.loads((ROOT / "cases" /
                           "heat-l-shaped-32x32.json").read_text())
        data["mesh"]["physical_boundary_fluxes"] = {"TopLeftSink": 100.0}
        with self.assertRaisesRegex(CaseConfigError, "sink group"):
            load_case(self.write_case_in_cases_directory(data))

        data = json.loads((ROOT / "cases" /
                           "heat-l-shaped-32x32.json").read_text())
        data["mesh"]["physical_boundary_ids"]["Insulated"] = 2
        with self.assertRaisesRegex(CaseConfigError, "sharing a canonical"):
            load_case(self.write_case_in_cases_directory(data))

    def test_zero_heat_source_requires_positive_gmsh_boundary_flux(self):
        data = json.loads((ROOT / "cases" /
                           "heat-l-shaped-32x32.json").read_text())
        data["mesh"]["physical_boundary_fluxes"] = {}
        with self.assertRaisesRegex(CaseConfigError, "positive net integrated"):
            load_case(self.write_case_in_cases_directory(data))

        data = json.loads((ROOT / "cases" /
                           "heat-l-shaped-32x32.json").read_text())
        data["mesh"]["physical_boundary_fluxes"] = {
            "RightFlux": 100.0,
            "Insulated": -200.0,
        }
        with self.assertRaisesRegex(CaseConfigError, "positive net integrated"):
            load_case(self.write_case_in_cases_directory(data))

    def test_imported_gmsh_heat_uniformly_refines_cell_roles(self):
        case = load_case(
            ROOT / "cases" / "heat-gmsh-domain-regions-refined-2d.json")
        self.assertEqual(case["mesh"]["effective_subdivisions"], [6, 4])
        self.assertEqual(case["mesh"]["domain_role_codes_yx"], [
            0, 0, 1, 1, 2, 2,
            0, 0, 1, 1, 2, 2,
            2, 2, 0, 0, 1, 1,
            2, 2, 0, 0, 1, 1,
        ])
        self.assertEqual(case["mesh"]["cell_spacing"], [0.5, 0.5])

    def test_imported_gmsh_heat_requires_mapping_every_physical_cell_group(self):
        data = json.loads((ROOT / "cases" /
                           "heat-gmsh-domain-regions-2d.json").read_text())
        data["domain_regions"] = data["domain_regions"][:-1]
        path = ROOT / "cases" / ".tmp-gmsh-missing-role.json"
        path.write_text(json.dumps(data))
        self.addCleanup(path.unlink, missing_ok=True)
        with self.assertRaisesRegex(CaseConfigError, "must all map"):
            load_case(path)

    def test_accepts_connected_beso_only_on_supported_case(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimizer"] = "BESO_CONNECTED"
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["optimizer"], "BESO_CONNECTED")
        self.assertEqual(resolved["physics"], "elasticity")
        self.assertEqual(resolved["dimension"], 2)

    def test_eso_rejects_subcell_budget_and_unsupported_controls(self):
        for options, error in ((dict(move_limit=.0001), "smaller than one cell"),
                               (dict(change_tolerance=.1), "change_tolerance"),
                               (dict(beso_stability_window=1), "only for BESO"),
                               (dict(penalty=2), "binary linear"),
                               (dict(design_filter="two_field_density"), "identity or one_field")):
            data = json.loads((ROOT / "cases/eso-cantilever-2d-smoke.json").read_text())
            data["optimization"].update(options)
            with self.subTest(options=options), self.assertRaisesRegex(CaseConfigError, error):
                load_case(self.write_case(data))

    def test_binary_partial_load_faces_and_connected_path_budget(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["mesh"].update(nx=10, ny=10)
        data["load"]["patch"].update(center_y=0.5, width_y=0.21)
        for optimizer in ("BESO", "BESO_CONNECTED", "ESO"):
            data["optimizer"] = optimizer
            data["optimization"]["volume_fraction"] = 0.13
            with self.assertRaisesRegex(CaseConfigError, "attachment cells"):
                load_case(self.write_case(data))
        data["optimizer"] = "BESO_CONNECTED"
        for mode in ("full", "connected_random"):
            data["optimization"].update(beso_initialization=mode, volume_fraction=0.21)
            with self.assertRaisesRegex(CaseConfigError, "connected support path"):
                load_case(self.write_case(data))
            data["optimization"]["volume_fraction"] = 0.22
            self.assertEqual(load_case(self.write_case(data))["optimizer"], "BESO_CONNECTED")

    def test_accepts_seeded_connected_beso_initialization(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimizer"] = "BESO_CONNECTED"
        data["optimization"]["beso_initialization"] = "connected_random"
        data["optimization"]["beso_initial_seed"] = 17
        resolved = load_case(self.write_case(data))
        self.assertEqual(
            resolved["optimization"]["beso_initialization"], "connected_random"
        )
        self.assertEqual(resolved["optimization"]["beso_initial_seed"], 17)

    def test_rejects_connected_random_initialization_outside_connected_beso(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimizer"] = "BESO"
        data["optimization"]["beso_initialization"] = "connected_random"
        with self.assertRaisesRegex(CaseConfigError, "requires BESO_CONNECTED"):
            load_case(self.write_case(data))

        data["optimizer"] = "OC"
        with self.assertRaisesRegex(CaseConfigError, "available only for BESO"):
            load_case(self.write_case(data))


    def test_accepts_beso_candidate_diagnostics_at_multiple_states(self):
        data = json.loads(
            (ROOT / "cases" / "beso-cantilever-2d.json").read_text()
        )
        data["optimizer"] = "BESO_CONNECTED"
        data["optimization"]["beso_candidate_reanalysis_count"] = 8
        data["optimization"]["beso_candidate_reanalysis_state_count"] = 5
        data["optimization"]["beso_candidate_reanalysis_state_interval"] = 10
        data["optimization"]["beso_candidate_reanalysis_cg_iterations"] = 160
        resolved = load_case(self.write_case(data))
        self.assertEqual(
            resolved["optimization"]["beso_candidate_reanalysis_state_count"], 5
        )
        self.assertEqual(
            resolved["optimization"]["beso_candidate_reanalysis_state_interval"], 10
        )
        self.assertEqual(
            resolved["optimization"]["beso_candidate_reanalysis_cg_iterations"], 160
        )

    def test_beso_candidate_diagnostics_require_assembled_q1(self):
        base = json.loads(
            (ROOT / "cases" / "beso-cantilever-2d.json").read_text()
        )
        base["optimizer"] = "BESO_CONNECTED"
        base["optimization"]["beso_candidate_reanalysis_count"] = 8
        for changes in (
            {"discretization": {"polynomial_degree": 2}},
            {"operator_representation": "matrix_free"},
        ):
            data = json.loads(json.dumps(base))
            data.update(changes)
            with self.subTest(changes=changes), self.assertRaisesRegex(
                CaseConfigError, "currently require assembled Q1"
            ):
                load_case(self.write_case(data))

    def test_rejects_multistate_beso_diagnostic_when_disabled(self):
        data = json.loads(
            (ROOT / "cases" / "beso-cantilever-2d.json").read_text()
        )
        data["optimizer"] = "BESO_CONNECTED"
        data["optimization"]["beso_candidate_reanalysis_state_count"] = 2
        with self.assertRaisesRegex(CaseConfigError, "must be 1 when candidate reanalysis is disabled"):
            load_case(self.write_case(data))

    def test_rejects_connected_beso_on_heat(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimizer"] = "BESO_CONNECTED"
        data["physics"] = "heat"
        data["benchmark"] = "volume_to_sink"
        with self.assertRaisesRegex(CaseConfigError, "BESO variants"):
            load_case(self.write_case(data))

    def test_accepts_gcmma_supported_continuous_elasticity_mappings(self):
        data = json.loads(
            (ROOT / "cases" / "elasticity-single-load-cantilever-reference-2d.json")
            .read_text()
        )
        data["optimizer"] = "GCMMA"
        data["optimization"]["design_filter"] = "identity"
        data["optimization"]["filter_radius"] = 0.0
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["optimizer"], "GCMMA")
        self.assertEqual(resolved["optimization"]["design_filter"], "identity")

        data["optimization"]["design_filter"] = "two_field_density"
        data["optimization"]["filter_radius"] = 0.15
        resolved = load_case(self.write_case(data))
        self.assertEqual(
            resolved["optimization"]["design_filter"], "two_field_density"
        )

    def test_accepts_gcmma_heat_volume_to_sink_case(self):
        data = json.loads((ROOT / "cases" / "gcmma-heat-2d.json").read_text())
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["optimizer"], "GCMMA")
        self.assertEqual(resolved["physics"], "heat")
        self.assertEqual(resolved["benchmark"], "volume_to_sink")
        self.assertEqual(resolved["response"]["type"], "thermal_compliance")

    def test_gcmma_two_load_objective_selection(self):
        for physics in ("elasticity", "heat"):
            data = json.loads((ROOT / f"cases/gcmma-{physics}-loads-2d.json").read_text())
            for mode in ("weighted_sum", "worst_case"):
                data["load"]["aggregation"] = mode
                case = load_case(self.write_case(data))
                self.assertEqual(case["load"]["aggregation"], mode)
                self.assertEqual(len(case["load"]["cases"]), 2)
            data["load"].update(aggregation="single", objective_case="B")
            if physics == "elasticity":
                self.assertEqual(load_case(self.write_case(data))["load"]["objective_case"], "B")
                data["load"]["objective_case"] = "C"
            with self.assertRaisesRegex(CaseConfigError, "objective_case"):
                load_case(self.write_case(data))

    def test_rejects_gcmma_outside_supported_physics_dimension_or_benchmark(self):
        base = json.loads(
            (ROOT / "cases" / "elasticity-single-load-cantilever-reference-2d.json")
            .read_text()
        )
        base["optimizer"] = "GCMMA"
        cases = (
            ({"physics": "heat", "benchmark": "uniform_square_center_sink"},
             "2D elasticity cantilever compliance and 2D heat"),
            ({"dimension": 3}, "2D elasticity cantilever"),
            ({"benchmark": "mbb_half"}, "2D elasticity cantilever"),
            ({"load": {"vertical_traction": -1.0,
                       "cases": [{"name": "first"}, {"name": "second"}]}},
             "either load.cases or the legacy"),
        )
        for updates, message in cases:
            with self.subTest(updates=updates):
                data = json.loads(json.dumps(base))
                for key, value in updates.items():
                    if key == "load":
                        data["load"] = value
                    else:
                        data[key] = value
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case(data))

    def test_rejects_gcmma_unsupported_constraints_mapping_and_material_gradients(self):
        base = json.loads(
            (ROOT / "cases" / "elasticity-single-load-cantilever-reference-2d.json")
            .read_text()
        )
        base["optimizer"] = "GCMMA"
        updates = (
            ({"constraints": [{"type": "mean_temperature"}]},
             "response constraints are unsupported"),
            ({"optimization": {"design_filter": "one_field_sensitivity"}},
             "sensitivity filtering and projection are unsupported"),
            ({"optimization": {"design_filter": "three_field_projected"}},
             "sensitivity filtering and projection are unsupported"),
            ({"optimization": {"regularization_type": "gradient"}},
             "does not support density regularization"),
            ({"optimization": {"penalty": 0.5}},
             "SIMP gradients currently require penalty"),
            ({"optimization": {"material_interpolation": "RAMP",
                                "ramp_parameter": -0.1}},
             "RAMP gradients currently require nonnegative"),
        )
        for change, message in updates:
            with self.subTest(change=change):
                data = json.loads(json.dumps(base))
                if "constraints" in change:
                    data["constraints"] = change["constraints"]
                if "optimization" in change:
                    data["optimization"].update(change["optimization"])
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case(data))

    def test_accepts_beso_rate_decay_and_stability_settings(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimization"].update({
            "beso_rate_decay_iterations": 80,
            "beso_final_evolutionary_rate": 0.005,
            "beso_stability_window": 8,
        })
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["optimization"]["beso_rate_decay_iterations"], 80)
        self.assertEqual(resolved["optimization"]["beso_stability_window"], 8)

    def test_accepts_independent_beso_volume_addition_and_swap_budgets(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimization"].update({
            "beso_volume_evolution_rate": 0.01,
            "beso_maximum_addition_ratio": 0.02,
            "beso_swap_budget_ratio": 0.01,
        })
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["optimization"]["beso_volume_evolution_rate"], 0.01)
        self.assertEqual(resolved["optimization"]["beso_maximum_addition_ratio"], 0.02)
        self.assertEqual(resolved["optimization"]["beso_swap_budget_ratio"], 0.01)

    def test_accepts_independent_beso_budgets_at_fixed_target_volume(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimization"].update({
            "beso_maximum_addition_ratio": 0.02,
            "beso_swap_budget_ratio": 0.002,
        })
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["optimization"]["beso_volume_evolution_rate"], 0.0)
        self.assertEqual(resolved["optimization"]["beso_maximum_addition_ratio"], 0.02)
        self.assertEqual(resolved["optimization"]["beso_swap_budget_ratio"], 0.002)

        data["optimization"].update({
            "beso_maximum_addition_ratio": 0.005,
            "beso_swap_budget_ratio": 0.01,
        })
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["optimization"]["beso_maximum_addition_ratio"], 0.005)
        self.assertEqual(resolved["optimization"]["beso_swap_budget_ratio"], 0.01)

        data["optimization"]["beso_swap_tabu_updates"] = 4
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["optimization"]["beso_swap_tabu_updates"], 4)

    def test_rejects_volume_evolving_beso_without_independent_swap_budget(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimization"]["beso_volume_evolution_rate"] = 0.01
        with self.assertRaisesRegex(CaseConfigError, "swap_budget_ratio"):
            load_case(self.write_case(data))

    def test_rejects_invalid_beso_final_rate(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimization"]["beso_final_evolutionary_rate"] = 0.03
        data["optimization"]["beso_rate_decay_iterations"] = 80
        with self.assertRaisesRegex(CaseConfigError, "beso_final_evolutionary_rate"):
            load_case(self.write_case(data))

    def test_fixed_rate_beso_does_not_validate_unused_final_rate_bound(self):
        data = json.loads((ROOT / "cases" / "beso-cantilever-2d.json").read_text())
        data["optimization"]["move_limit"] = 0.001
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["optimization"]["beso_rate_decay_iterations"], 0)

    def test_accepts_and_resolves_minimal_case(self):
        path = self.write_case({"name": "cantilever"})
        case = load_case(path)
        self.assertEqual(case["name"], "cantilever")
        self.assertEqual(case["run_mode"], "optimization")
        self.assertEqual(case["physics"], "elasticity")
        self.assertEqual(case["formulation"], "NAND")
        self.assertEqual(case["dimension"], 2)
        self.assertEqual(case["mesh"]["nx"], 40)
        self.assertEqual(case["mesh"]["origin"], [0.0, 0.0])
        self.assertEqual(case["mesh"]["effective_subdivisions"], [40, 20])
        self.assertEqual(case["optimization"]["volume_fraction"], 0.4)
        self.assertEqual(case["optimization"]["penalty"], 3.0)
        self.assertEqual(case["optimization"]["penalty_final"], 3.0)
        self.assertEqual(case["optimization"]["penalty_continuation_iterations"], 0)
        self.assertEqual(case["optimization"]["material_interpolation"], "SIMP")
        self.assertEqual(case["optimization"]["ramp_parameter"], 3.0)
        self.assertEqual(case["optimization"]["ramp_parameter_final"], 3.0)
        self.assertEqual(case["optimization"]["ramp_parameter_continuation_iterations"], 0)
        self.assertEqual(case["optimization"]["design_filter"],
                         "two_field_density")
        self.assertEqual(case["optimization"]["filter_storage"], "csr")
        self.assertEqual(case["optimization"]["projection_threshold"], 0.5)
        self.assertEqual(case["optimization"]["projection_mode"], "single")
        self.assertEqual(case["optimization"]["projection_threshold_offset"], 0.05)
        self.assertEqual(case["optimization"]["projection_beta"], 1.0)
        self.assertEqual(case["optimization"]["projection_beta_final"], 1.0)
        self.assertEqual(
            case["optimization"]["projection_beta_continuation_iterations"], 0
        )
        self.assertEqual(case["optimization"]["regularization_type"], "none")
        self.assertEqual(case["optimization"]["regularization_weight"], 0.0)
        self.assertEqual(case["optimization"]["regularization_length_scale"], 1.0)
        self.assertEqual(case["realization"]["enabled"], False)
        self.assertEqual(case["realization"]["threshold"], 0.5)
        self.assertEqual(case["realization"]["extrusion_thickness"], 0.05)
        self.assertEqual(case["realization"]["units"], "m")
        self.assertEqual(case["realization"]["attachments"], [])
        self.assertEqual(case["outputs"]["density_field"], "final")
        self.assertEqual(case["linear_solver"], "SparseDirectUMFPACK")
        self.assertEqual(case["discretization"]["polynomial_degree"], 1)
        self.assertEqual(case["constraints"], [])

    def test_accepts_on_the_fly_filter_storage_and_rejects_unknown_storage(self):
        case = load_case(self.write_case({
            "name": "on-the-fly-filter",
            "optimization": {"filter_storage": "on_the_fly"},
        }))
        self.assertEqual(case["optimization"]["filter_storage"], "on_the_fly")
        for value in ("dense", [], None):
            with self.subTest(value=value), self.assertRaisesRegex(
                    CaseConfigError, "optimization.filter_storage"):
                load_case(self.write_case({
                    "name": "bad-filter-storage",
                    "optimization": {"filter_storage": value},
                }))

    def test_accepts_fixed_density_reference_mode_without_updates(self):
        case = load_case(self.write_case({
            "name": "fixed-density-heat",
            "physics": "heat",
            "run_mode": "fixed_density_reference",
            "optimization": {"iterations": 0},
        }))
        self.assertEqual(case["run_mode"], "fixed_density_reference")
        self.assertEqual(case["optimization"]["iterations"], 0)

    def test_rejects_inconsistent_fixed_density_run_mode_and_budget(self):
        for data in (
            {"name": "zero-step-optimization", "optimization": {"iterations": 0}},
            {"name": "reference-with-updates", "run_mode": "fixed_density_reference",
             "optimization": {"iterations": 1}},
            {"name": "unknown-run-mode", "run_mode": "solve"},
        ):
            with self.subTest(case=data), self.assertRaises(CaseConfigError):
                load_case(self.write_case(data))

    def test_mesh_origin_defaults_to_dimension_appropriate_zero_vector(self):
        case_3d = load_case(self.write_case({
            "name": "zero-origin-3d",
            "physics": "heat",
            "dimension": 3,
            "mesh": {"type": "generated_box", "nx": 4, "ny": 3,
                     "nz": 2, "width": 1.0, "height": 1.0, "depth": 1.0},
        }))
        self.assertEqual(case_3d["mesh"]["origin"], [0.0, 0.0, 0.0])

    def test_accepts_translated_anisotropic_2d_cantilever_and_heat_domains(self):
        elasticity = load_case(self.write_case({
            "name": "translated-anisotropic-cantilever",
            "physics": "elasticity",
            "mesh": {"nx": 24, "ny": 12, "origin": [-1.25, 2.5],
                     "width": 3.4, "height": 0.6},
            "load": {"patch": {"center_y": 0.55, "width_y": 0.2}},
        }))
        self.assertEqual(elasticity["mesh"]["origin"], [-1.25, 2.5])
        self.assertEqual((elasticity["mesh"]["width"],
                          elasticity["mesh"]["height"]), (3.4, 0.6))
        self.assertEqual(elasticity["load"]["patch"]["center_y"], 0.55)

        heat = load_case(self.write_case({
            "name": "translated-anisotropic-heat",
            "physics": "heat",
            "optimizer": "MMA",
            "mesh": {"nx": 30, "ny": 10, "origin": [4.0, -3.5],
                     "width": 2.4, "height": 0.5},
            "load": {
                "sink": {"center_y": 0.4, "width_y": 0.2},
                "source_regions": [{
                    "name": "hot-strip", "intensity": 2.0,
                    "bounds": {"x": [0.2, 0.4], "y": [0.3, 0.8]},
                }],
            },
            "response": {
                "type": "mean_temperature",
                "region": {"name": "core", "x_min": 0.1, "x_max": 0.7,
                           "y_min": 0.2, "y_max": 0.9},
            },
        }))
        self.assertEqual(heat["mesh"]["origin"], [4.0, -3.5])
        self.assertEqual((heat["mesh"]["width"], heat["mesh"]["height"]),
                         (2.4, 0.5))
        self.assertEqual(heat["load"]["sink"],
                         {"center_y": 0.4, "width_y": 0.2})
        self.assertEqual(heat["load"]["source_regions"][0]["bounds"],
                         {"x": [0.2, 0.4], "y": [0.3, 0.8]})
        self.assertEqual(heat["response"]["region"]["x_max"], 0.7)

    def test_rejects_invalid_or_wrong_dimension_mesh_origin(self):
        for origin in ([-1.0], [0.0, 0.0, 0.0], [float("nan"), 0.0],
                       [float("inf"), 0.0], [True, 0.0], "0,0"):
            with self.subTest(origin=origin):
                with self.assertRaisesRegex(CaseConfigError, "mesh.origin"):
                    load_case(self.write_case({
                        "name": "invalid-origin",
                        "mesh": {"origin": origin},
                    }))
        with self.assertRaisesRegex(CaseConfigError, "mesh.origin"):
            load_case(self.write_case({
                "name": "short-3d-origin",
                "physics": "heat",
                "dimension": 3,
                "mesh": {"type": "generated_box", "nx": 2, "ny": 2,
                         "nz": 2, "width": 1.0, "height": 1.0,
                         "depth": 1.0, "origin": [0.0, 0.0]},
            }))

    def test_translated_cantilever_box(self):
        case = {"name": "moved-3d-cantilever", "physics": "elasticity",
                "benchmark": "cantilever", "dimension": 3,
                "mesh": {"type": "generated_box", "nx": 4, "ny": 3, "nz": 2,
                         "width": 3.0, "height": 1.5, "depth": .75,
                         "origin": [-1.25, 2.0, .1]}}
        resolved = load_case(self.write_case(case))
        self.assertEqual(resolved["mesh"]["origin"], [-1.25, 2.0, .1])
        case["mesh"]["origin"][0] = 1e100
        with self.assertRaisesRegex(CaseConfigError, "finite positive box"):
            load_case(self.write_case(case))

    def test_translated_heat_box(self):
        case = {"name": "moved-3d-heat", "physics": "heat", "dimension": 3,
                "mesh": {"type": "generated_box", "nx": 4, "ny": 3, "nz": 2,
                         "width": 3., "height": 1.5, "depth": .75,
                         "origin": [-1.25, 2.5, .375]}}
        resolved = load_case(self.write_case(case))
        self.assertEqual(resolved["mesh"]["origin"], [-1.25, 2.5, .375])
        self.assertEqual(resolved["mesh"]["depth"], .75)

    def test_beam_and_centered_sink_geometry_rules(self):
        for benchmark, physics, width, height in (
                ("mbb_half", "elasticity", 4., 1.5),
                ("uniform_square_center_sink", "heat", 2., 2.)):
            case = {"name": "moved", "physics": physics, "benchmark": benchmark,
                    "mesh": {"width": width, "height": height, "origin": [-1., 2.]}}
            if physics == "heat":
                case["load"] = {"sink": {"center_y": .5, "width_y": .25}}
            with self.subTest(benchmark=benchmark):
                resolved = load_case(self.write_case(case))
                self.assertEqual(resolved["mesh"]["origin"], [-1., 2.])
        with self.assertRaisesRegex(CaseConfigError, "MBB elasticity requires plane_stress"):
            load_case(self.write_case({"name": "strain", "physics": "elasticity",
                "benchmark": "mbb_half", "discretization": {"kinematics": "plane_strain"}}))
        case["mesh"]["height"] = 1.9
        with self.assertRaisesRegex(CaseConfigError, "square domain"):
            load_case(self.write_case(case))
        with self.assertRaisesRegex(CaseConfigError, "mesh geometry variation"):
            load_case(self.write_case({"name": "moved-full", "physics": "elasticity",
                "benchmark": "mbb_full", "mesh": {"width": 3., "height": 1.,
                                                   "origin": [.1, 0.]}}))

    def test_normalized_response_regions_remain_bounded_on_variable_domain(self):
        data = {
            "name": "bounded-normalized-region",
            "physics": "heat",
            "optimizer": "MMA",
            "mesh": {"nx": 20, "ny": 8, "origin": [2.0, -1.0],
                     "width": 3.0, "height": 0.8},
            "response": {
                "type": "mean_temperature",
                "region": {"name": "core", "x_min": 0.1, "x_max": 0.9,
                           "y_min": 0.2, "y_max": 0.8},
            },
        }
        self.assertEqual(load_case(self.write_case(data))["mesh"]["origin"],
                         [2.0, -1.0])
        data["response"]["region"]["x_max"] = 1.01
        with self.assertRaisesRegex(CaseConfigError, "response.region bounds"):
            load_case(self.write_case(data))

    def test_polynomial_degree_q2_supported_paths(self):
        q2_heat = load_case(self.write_case({
            "name": "q2-heat",
            "physics": "heat",
            "discretization": {"polynomial_degree": 2},
            "mesh": {"nx": 8, "ny": 4, "width": 1.0, "height": 1.0},
        }))
        self.assertEqual(q2_heat["discretization"]["polynomial_degree"], 2)
        q2_center_sink = load_case(self.write_case({
            "name": "q2-center-sink-heat",
            "physics": "heat",
            "benchmark": "uniform_square_center_sink",
            "discretization": {"polynomial_degree": 2},
            "linear_solver": "SparseDirectUMFPACK",
            "operator_representation": "assembled",
            "load": {"heat_source": 1.0,
                     "sink": {"center_y": 0.5, "width_y": 0.05}},
            "mesh": {"nx": 20, "ny": 20, "width": 1.0, "height": 1.0},
        }))
        self.assertEqual(q2_center_sink["benchmark"], "uniform_square_center_sink")
        self.assertEqual(q2_center_sink["discretization"]["polynomial_degree"], 2)
        q2_heat_3d = load_case(self.write_case({
            "name": "q2-heat-3d",
            "physics": "heat",
            "dimension": 3,
            "discretization": {"polynomial_degree": 2},
            "mesh": {"type": "generated_box", "nx": 4, "ny": 3,
                     "nz": 2, "width": 1.0, "height": 1.0,
                     "depth": 1.0},
        }))
        self.assertEqual(q2_heat_3d["dimension"], 3)
        q2_elasticity = load_case(self.write_case({
            "name": "q2-elasticity",
            "physics": "elasticity",
            "discretization": {"polynomial_degree": 2},
            "mesh": {"nx": 8, "ny": 4, "width": 2.0, "height": 1.0},
        }))
        self.assertEqual(q2_elasticity["discretization"]["polynomial_degree"], 2)
        q2_mbb = load_case(self.write_case({
            "name": "q2-mbb",
            "physics": "elasticity",
            "benchmark": "mbb_half",
            "discretization": {"polynomial_degree": 2},
            "mesh": {"nx": 8, "ny": 4, "width": 3.0, "height": 1.0},
        }))
        self.assertEqual(q2_mbb["benchmark"], "mbb_half")
        q2_elasticity_3d = load_case(self.write_case({
            "name": "q2-elasticity-3d",
            "physics": "elasticity",
            "dimension": 3,
            "benchmark": "cantilever",
            "discretization": {"polynomial_degree": 2},
            "mesh": {"type": "generated_box", "nx": 4, "ny": 3,
                     "nz": 2, "width": 2.0, "height": 1.0,
                     "depth": 1.0},
        }))
        self.assertEqual(q2_elasticity_3d["dimension"], 3)
        self.assertEqual(q2_elasticity_3d["discretization"]["polynomial_degree"], 2)

        q2_matrix_free_cases = [
            {"physics": "heat", "benchmark": "volume_to_sink",
             "mesh": {"type": "generated_rectangle", "nx": 8, "ny": 6,
                      "width": 1.0, "height": 1.0}},
            {"physics": "heat", "dimension": 3,
             "benchmark": "volume_to_sink",
             "mesh": {"type": "generated_box", "nx": 2, "ny": 2,
                      "nz": 2, "width": 1.0, "height": 1.0,
                      "depth": 1.0}},
            {"physics": "elasticity", "benchmark": "cantilever",
             "mesh": {"type": "generated_rectangle", "nx": 8, "ny": 4,
                      "width": 2.0, "height": 1.0}},
            {"physics": "elasticity", "dimension": 3,
             "benchmark": "cantilever",
             "mesh": {"type": "generated_box", "nx": 2, "ny": 2,
                      "nz": 2, "width": 2.0, "height": 1.0,
                      "depth": 1.0}},
        ]
        for index, overrides in enumerate(q2_matrix_free_cases):
            case = {
                "name": f"q2-matrix-free-{index}",
                "discretization": {"polynomial_degree": 2},
                "operator_representation": "matrix_free",
                "linear_solver": "CGJacobi",
                **overrides,
            }
            resolved = load_case(self.write_case(case))
            self.assertEqual(resolved["operator_representation"], "matrix_free")
            self.assertEqual(resolved["discretization"]["polynomial_degree"], 2)

        invalid_cases = [
            {"discretization": {"polynomial_degree": 0}},
            {"discretization": {"polynomial_degree": 3}},
            {"discretization": {"polynomial_degree": 2},
             "operator_representation": "matrix_free",
             "linear_solver": "SparseDirectUMFPACK"},
            {"discretization": {"polynomial_degree": 2},
             "operator_representation": "matrix_free_cpu",
             "linear_solver": "CGJacobi"},
            {"discretization": {"polynomial_degree": 2},
             "benchmark": "uniform_square_center_sink",
             "response": {"type": "mean_temperature"}},
            {"discretization": {"polynomial_degree": 2},
             "response": {"type": "mean_temperature"}},
            {"discretization": {"polynomial_degree": 2},
             "physics": "elasticity", "benchmark": "mbb_half",
             "operator_representation": "matrix_free",
             "linear_solver": "CGJacobi"},
            {"discretization": {"polynomial_degree": 2},
             "physics": "elasticity", "benchmark": "unknown"},
            {"discretization": {"polynomial_degree": 2},
             "dimension": 3,
             "operator_representation": "matrix_free_cpu",
             "linear_solver": "CGJacobi",
             "mesh": {"type": "generated_box", "nx": 2, "ny": 2,
                      "nz": 2, "width": 1.0, "height": 1.0,
                      "depth": 1.0}},
            {"discretization": {"polynomial_degree": 2},
             "physics": "elasticity", "dimension": 3,
             "benchmark": "cantilever",
             "operator_representation": "matrix_free",
             "mesh": {"type": "generated_box", "nx": 2, "ny": 2,
                      "nz": 2, "width": 2.0, "height": 1.0,
                      "depth": 1.0}},
        ]
        for index, settings in enumerate(invalid_cases):
            case = {"name": f"invalid-q2-{index}", "physics": "heat",
                    "mesh": {"width": 1.0, "height": 1.0}}
            case.update(settings)
            with self.subTest(case=index), self.assertRaises(CaseConfigError):
                load_case(self.write_case(case))

        with self.assertRaisesRegex(CaseConfigError, "preflight limit"):
            load_case(self.write_case({
                "name": "q2-budget",
                "physics": "heat",
                "discretization": {"polynomial_degree": 2},
                "mesh": {"nx": 128, "ny": 128,
                         "width": 1.0, "height": 1.0},
            }))

    def test_3d_direct_q2_budget_accepts_measured_1024_cell_rung(self):
        case = load_case(self.write_case({
            "name": "q2-direct-3d-measured-rung",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "dimension": 3,
            "run_mode": "fixed_density_reference",
            "linear_solver": "SparseDirectUMFPACK",
            "optimization": {"iterations": 0},
            "discretization": {"polynomial_degree": 2},
            "mesh": {"type": "generated_box", "nx": 8, "ny": 8,
                     "nz": 16, "width": 2.0, "height": 1.0,
                     "depth": 1.0},
        }))
        self.assertEqual(case["mesh"]["effective_subdivisions"], [8, 8, 16])

        with self.assertRaisesRegex(CaseConfigError, "preflight limit"):
            load_case(self.write_case({
                "name": "q2-direct-3d-over-measured-rung",
                "physics": "elasticity",
                "benchmark": "cantilever",
                "dimension": 3,
                "run_mode": "fixed_density_reference",
                "linear_solver": "SparseDirectUMFPACK",
                "optimization": {"iterations": 0},
                "discretization": {"polynomial_degree": 2},
                "mesh": {"type": "generated_box", "nx": 8, "ny": 8,
                         "nz": 17, "width": 2.0, "height": 1.0,
                         "depth": 1.0},
            }))

    def test_3d_iterative_q2_budget_accepts_32_cube_reference_rung(self):
        case = load_case(self.write_case({
            "name": "q2-matrix-free-3d-reference-rung",
            "physics": "heat",
            "benchmark": "volume_to_sink",
            "dimension": 3,
            "run_mode": "fixed_density_reference",
            "linear_solver": "CGJacobi",
            "operator_representation": "matrix_free",
            "optimization": {"iterations": 0},
            "discretization": {"polynomial_degree": 2},
            "mesh": {"type": "generated_box", "nx": 32, "ny": 32,
                     "nz": 32, "width": 1.0, "height": 1.0,
                     "depth": 1.0},
        }))
        self.assertEqual(case["mesh"]["effective_subdivisions"],
                         [32, 32, 32])

        with self.assertRaisesRegex(CaseConfigError, "preflight limit"):
            load_case(self.write_case({
                "name": "q2-matrix-free-3d-over-reference-rung",
                "physics": "heat",
                "benchmark": "volume_to_sink",
                "dimension": 3,
                "run_mode": "fixed_density_reference",
                "linear_solver": "CGJacobi",
                "operator_representation": "matrix_free",
                "optimization": {"iterations": 0},
                "discretization": {"polynomial_degree": 2},
                "mesh": {"type": "generated_box", "nx": 33, "ny": 32,
                         "nz": 32, "width": 1.0, "height": 1.0,
                         "depth": 1.0},
            }))

        with self.assertRaisesRegex(CaseConfigError, "preflight limit"):
            load_case(self.write_case({
                "name": "q2-assembled-3d-keeps-conservative-budget",
                "physics": "heat",
                "benchmark": "volume_to_sink",
                "dimension": 3,
                "run_mode": "fixed_density_reference",
                "linear_solver": "CGJacobi",
                "operator_representation": "assembled",
                "optimization": {"iterations": 0},
                "discretization": {"polynomial_degree": 2},
                "mesh": {"type": "generated_box", "nx": 21, "ny": 20,
                         "nz": 20, "width": 1.0, "height": 1.0,
                         "depth": 1.0},
            }))

    def test_accepts_heat_mean_temperature_inequality_constraint(self):
        case = load_case(self.write_case({
            "name": "heat-temperature-cap",
            "physics": "heat",
            "optimizer": "MMA",
            "mesh": {"width": 1.0, "height": 1.0},
            "response": {"type": "thermal_compliance"},
            "constraints": [{
                "type": "mean_temperature",
                "upper_bound": 1.25,
                "scale": 1.25,
                "region": {
                    "name": "heated-zone",
                    "x_min": 0.25, "x_max": 0.75,
                    "y_min": 0.25, "y_max": 0.75,
                },
            }],
        }))
        self.assertEqual(len(case["constraints"]), 1)
        self.assertEqual(case["constraints"][0]["type"], "mean_temperature")

    def test_accepts_heat_ks_maximum_temperature_constraints_in_2d_and_3d(self):
        common_constraint = {
            "type": "ks_maximum_temperature",
            "upper_bound": 10.0,
            "scale": 10.0,
            "ks_parameter": 2.5,
            "region": {
                "name": "hot-core", "x_min": 0.25, "x_max": 0.75,
                "y_min": 0.25, "y_max": 0.75,
            },
        }
        two_d = load_case(self.write_case({
            "name": "heat-ks-cap-2d", "physics": "heat",
            "optimizer": "MMA", "mesh": {"width": 1.0, "height": 1.0},
            "response": {"type": "thermal_compliance"},
            "constraints": [common_constraint],
        }))
        self.assertEqual(two_d["constraints"][0]["ks_parameter"], 2.5)

        three_d_constraint = {
            **common_constraint,
            "region": {**common_constraint["region"],
                       "z_min": 0.25, "z_max": 0.75},
        }
        three_d = load_case(self.write_case({
            "name": "heat-ks-cap-3d", "physics": "heat", "dimension": 3,
            "optimizer": "MMA",
            "mesh": {"type": "generated_box", "nx": 2, "ny": 2,
                     "nz": 2, "width": 1.0, "height": 1.0, "depth": 1.0},
            "response": {"type": "thermal_compliance"},
            "constraints": [three_d_constraint],
        }))
        self.assertEqual(three_d["constraints"][0]["region"]["z_min"], 0.25)

    def test_accepts_gmsh_heat_ks_temperature_constraint(self):
        case_data = json.loads(
            (ROOT / "cases" / "heat-gmsh-domain-regions-2d.json").read_text()
        )
        case_data["optimizer"] = "MMA"
        case_data["response"] = {"type": "thermal_compliance"}
        case_data["constraints"] = [{
            "type": "ks_maximum_temperature", "upper_bound": 10.0,
            "scale": 10.0, "ks_parameter": 2.5,
            "region": {"name": "hot", "x_min": 0.25, "x_max": 0.75,
                       "y_min": 0.25, "y_max": 0.75},
        }]
        resolved = load_case(self.write_case_in_cases_directory(case_data))
        self.assertEqual(resolved["mesh"]["type"], "gmsh")
        self.assertEqual(resolved["constraints"][0]["type"],
                         "ks_maximum_temperature")

    def test_rejects_invalid_heat_ks_maximum_temperature_constraints(self):
        constraint = {
            "type": "ks_maximum_temperature",
            "upper_bound": 10.0,
            "scale": 10.0,
            "ks_parameter": 2.5,
            "region": {"name": "hot", "x_min": 0.25, "x_max": 0.75,
                       "y_min": 0.25, "y_max": 0.75},
        }
        for bad_parameter in (0.0, -1.0, float("nan"), "2.5"):
            with self.subTest(ks_parameter=bad_parameter):
                invalid = {**constraint, "ks_parameter": bad_parameter}
                with self.assertRaisesRegex(CaseConfigError,
                                            "ks_parameter must be positive and finite"):
                    load_case(self.write_case({
                        "name": "bad-heat-ks-cap", "physics": "heat",
                        "optimizer": "MMA",
                        "mesh": {"width": 1.0, "height": 1.0},
                        "response": {"type": "thermal_compliance"},
                        "constraints": [invalid],
                    }))
        for formulation, optimizer, physics in (
                ("SAND", "MMA", "heat"),
                ("NAND", "OC", "heat"),
                ("NAND", "MMA", "elasticity")):
            with self.subTest(formulation=formulation, optimizer=optimizer,
                              physics=physics):
                with self.assertRaises(CaseConfigError):
                    load_case(self.write_case({
                        "name": "unsupported-heat-ks-cap",
                        "physics": physics, "formulation": formulation,
                        "optimizer": optimizer,
                        "mesh": {"width": 1.0, "height": 1.0},
                        "response": {"type": "thermal_compliance"},
                        "constraints": [constraint],
                    }))

    def test_rejects_unsupported_response_constraint_combinations(self):
        constraint = {
            "type": "mean_temperature",
            "upper_bound": 1.0,
            "scale": 1.0,
            "region": {
                "name": "hot", "x_min": 0.0, "x_max": 1.0,
                "y_min": 0.0, "y_max": 1.0,
            },
        }
        cases = [
            ({"name": "unsupported-optimizer", "physics": "heat", "optimizer": "OC", "mesh": {"width": 1.0, "height": 1.0}, "constraints": [constraint]},
             "response constraints currently require"),
            ({"name": "unsupported-objective", "physics": "heat", "optimizer": "MMA", "mesh": {"width": 1.0, "height": 1.0},
              "response": {"type": "mean_temperature", "region": {
                  "name": "objective-region", "x_min": 0.0, "x_max": 1.0,
                  "y_min": 0.0, "y_max": 1.0,
              }},
              "constraints": [constraint]}, "thermal_compliance objective"),
        ]
        for case, message in cases:
            with self.subTest(case=case):
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case(case))

    def test_rejects_malformed_mean_temperature_constraint(self):
        with self.assertRaisesRegex(CaseConfigError, "upper_bound must be finite"):
            load_case(self.write_case({
                "name": "malformed-temperature-cap",
                "physics": "heat", "optimizer": "MMA",
                "mesh": {"width": 1.0, "height": 1.0},
                "constraints": [{
                    "type": "mean_temperature", "upper_bound": "hot",
                    "scale": 1.0,
                    "region": {"name": "hot", "x_min": 0.0, "x_max": 1.0,
                               "y_min": 0.0, "y_max": 1.0},
                }],
            }))

    def test_rejects_unsupported_density_output_selection(self):
        with self.assertRaisesRegex(CaseConfigError, "outputs.density_field"):
            load_case(self.write_case({
                "name": "bad-output",
                "outputs": {"density_field": "per_iteration"},
            }))

    def test_accepts_2d_cantilever_realization_attachments(self):
        case = load_case(self.write_case({
            "name": "realizable-cantilever",
            "mesh": {"nx": 4, "ny": 2, "width": 2.0, "height": 1.0},
            "realization": {
                "enabled": True,
                "threshold": 0.45,
                "extrusion_thickness": 0.05,
                "units": "m",
                "attachments": [
                    {"name": "clamp-left", "kind": "support", "side": "left",
                     "start": 0, "end": 1},
                    {"name": "traction-right", "kind": "load", "side": "right",
                     "start": 0, "end": 1},
                ],
            },
        }))
        self.assertTrue(case["realization"]["enabled"])
        self.assertEqual(len(case["realization"]["attachments"]), 2)

    def test_accepts_3d_cantilever_realization_with_matching_boundary_patches(self):
        case = load_case(self.write_case({
            "name": "realizable-cantilever-3d",
            "dimension": 3,
            "mesh": {"type": "generated_box", "nx": 8, "ny": 8, "nz": 8,
                     "width": 2.0, "height": 1.0, "depth": 1.0},
            "realization": {
                "enabled": True,
                "threshold": 0.5,
                "units": "m",
                "attachments": [
                    {"name": "clamp-left", "kind": "support", "face": "x_min",
                     "ranges": {"y": [0.0, 1.0], "z": [0.0, 1.0]}},
                    {"name": "centered-load", "kind": "load", "face": "x_max",
                     "ranges": {"y": [0.4, 0.6], "z": [0.4, 0.6]}},
                ],
            },
        }))
        self.assertEqual(case["dimension"], 3)
        self.assertEqual(len(case["realization"]["attachments"]), 2)

    def test_accepts_3d_heat_realization_preserving_cold_sink(self):
        case = load_case(ROOT / "cases/heat-volume-to-sink-3d-realization.json")
        self.assertTrue(case["realization"]["enabled"])
        self.assertEqual(case["realization"]["attachments"][0]["kind"], "sink")
        self.assertEqual(case["realization"]["attachments"][0]["face"], "x_min")

    def test_accepts_finite_localized_heat_sink_realization_cases(self):
        case_2d = load_case(ROOT / "cases/heat-local-sink-2d-realization.json")
        self.assertEqual(case_2d["load"]["sink"]["width_y"], 0.25)
        case_3d = load_case(ROOT / "cases/heat-local-sink-3d-realization.json")
        self.assertEqual(
            case_3d["load"]["sink_patch_3d"]["ranges"],
            {"y": [0.25, 0.75], "z": [0.25, 0.75]},
        )

    def test_accepts_two_named_elasticity_load_cases(self):
        case = load_case(ROOT / "cases/elasticity-two-load-cantilever-2d.json")
        self.assertEqual(
            [item["name"] for item in case["load"]["cases"]],
            ["upper-edge", "lower-edge"],
        )
        case_3d = load_case(ROOT / "cases/elasticity-two-load-cantilever-3d.json")
        self.assertEqual(case_3d["dimension"], 3)
        self.assertEqual(case_3d["load"]["cases"][0]["patch"]["center_z"], 0.5)

        refined = load_case(
            ROOT / "cases/elasticity-two-load-cantilever-120x60.json"
        )
        self.assertEqual(refined["mesh"]["nx"], 120)
        self.assertEqual(refined["mesh"]["ny"], 60)
        self.assertEqual(refined["linear_solver"], "CGJacobi")
        self.assertEqual(refined["operator_representation"], "matrix_free_cpu")
        self.assertEqual(refined["optimization"]["filter_radius"], 0.15)
        self.assertEqual(refined["optimization"]["change_tolerance"], 0.01)
        self.assertEqual(
            [item["patch"]["width_y"] for item in refined["load"]["cases"]],
            [0.2, 0.2],
        )

    def test_accepts_weighted_heat_source_cases_in_2d_and_3d(self):
        for dimension in (2, 3):
            case = load_case(ROOT / f"cases/heat-two-source-cases-{dimension}d.json")
            self.assertEqual(case["dimension"], dimension)
            self.assertEqual(
                [item["name"] for item in case["load"]["cases"]],
                ["upper-heater", "lower-heater"],
            )

    def test_accepts_worst_case_heat_aggregation_in_2d_and_3d(self):
        for dimension in (2, 3):
            case = load_case(ROOT / f"cases/heat-worst-case-sources-{dimension}d.json")
            self.assertEqual(case["load"]["aggregation"], "worst_case")
            self.assertEqual(len(case["load"]["cases"]), 2)

    def test_accepts_case_specific_heat_sinks_in_2d_and_3d(self):
        for dimension in (2, 3):
            case = json.loads(
                (ROOT / f"cases/heat-two-source-cases-{dimension}d.json").read_text()
            )
            sink = {"face": "x_min", "ranges": {"y": [0.2, 0.4]}}
            if dimension == 3:
                sink["ranges"]["z"] = [0.3, 0.7]
            case["load"]["cases"][0]["sink_patch"] = sink
            resolved = load_case(self.write_case(case))
            self.assertEqual(resolved["load"]["cases"][0]["sink_patch"], sink)
            self.assertNotIn("sink_patch", resolved["load"]["cases"][1])

    def test_accepts_simultaneous_2d_heat_sinks(self):
        case = load_case(ROOT / "cases/heat-two-sinks-2d.json")
        self.assertIn("internal-adaptation", case["name"])
        self.assertEqual(case["load"]["sinks"], [
            {"center_y": 0.25, "width_y": 0.125},
            {"center_y": 0.75, "width_y": 0.125},
        ])
        self.assertIsNone(case["load"]["sink"])
        self.assertEqual(case["formulation"], "NAND")

    def test_rejects_ambiguous_or_invalid_simultaneous_2d_heat_sinks(self):
        base = json.loads((ROOT / "cases/heat-two-sinks-2d.json").read_text())
        ambiguous = json.loads(json.dumps(base))
        ambiguous["load"]["sink"] = {"center_y": 0.5, "width_y": 0.25}
        overlap = json.loads(json.dumps(base))
        overlap["load"]["sinks"][1] = {"center_y": 0.35, "width_y": 0.25}
        out_of_bounds = json.loads(json.dumps(base))
        out_of_bounds["load"]["sinks"][0] = {"center_y": 0.1, "width_y": 0.3}
        wrong_dimension = json.loads(json.dumps(base))
        wrong_dimension["dimension"] = 3
        sand = json.loads(json.dumps(base))
        sand["formulation"] = "SAND"
        sand["optimization"]["design_filter"] = "identity"
        sand["optimization"]["filter_radius"] = 0.0
        sand["optimizer"] = "SAND_SQP"
        aliased = json.loads(json.dumps(base))
        aliased["load"]["sinks"] = [
            {"center_y": 0.20, "width_y": 0.002},
            {"center_y": 0.21, "width_y": 0.002},
        ]
        for case, message in (
            (ambiguous, "either load.sink or load.sinks"),
            (overlap, "must not overlap"),
            (out_of_bounds, "contained in the left edge"),
            (wrong_dimension, "2D heat cases only"),
            (sand, "currently require NAND"),
            (aliased, "distinct left-edge mesh face rows"),
        ):
            with self.subTest(message=message):
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case(case))

    def test_rejects_malformed_case_specific_heat_sinks(self):
        base = json.loads((ROOT / "cases/heat-two-source-cases-2d.json").read_text())
        bad_face = json.loads(json.dumps(base))
        bad_face["load"]["cases"][0]["sink_patch"] = {
            "face": "y_min", "ranges": {"y": [0.2, 0.4]}
        }
        bad_axis = json.loads(json.dumps(base))
        bad_axis["load"]["cases"][0]["sink_patch"] = {
            "face": "x_min", "ranges": {"z": [0.2, 0.4]}
        }
        bad_range = json.loads(json.dumps(base))
        bad_range["load"]["cases"][0]["sink_patch"] = {
            "face": "x_min", "ranges": {"y": [0.8, 0.2]}
        }
        for case in (bad_face, bad_axis, bad_range):
            with self.subTest(case=case["load"]["cases"][0]["sink_patch"]):
                with self.assertRaises(CaseConfigError):
                    load_case(self.write_case(case))

    def test_worst_case_load_case_validation(self):
        base = json.loads((ROOT / "cases/heat-single-source-reference-2d.json").read_text())
        base["load"]["aggregation"] = "worst_case"
        with self.assertRaisesRegex(CaseConfigError, "requires heat load.cases"):
            load_case(self.write_case(base))
        malformed = json.loads(
            (ROOT / "cases/heat-two-source-cases-2d.json").read_text()
        )
        malformed["load"]["aggregation"] = "average"
        with self.assertRaisesRegex(CaseConfigError, "must be weighted_sum or worst_case"):
            load_case(self.write_case(malformed))
        elasticity = json.loads(
            (ROOT / "cases/elasticity-two-load-cantilever-2d.json").read_text()
        )
        elasticity["load"]["aggregation"] = "worst_case"
        self.assertEqual(load_case(self.write_case(elasticity))["load"]["aggregation"],
                         "worst_case")
        elasticity_3d = json.loads(
            (ROOT / "cases/elasticity-two-load-cantilever-3d.json").read_text()
        )
        elasticity_3d["load"]["aggregation"] = "worst_case"
        with self.assertRaisesRegex(CaseConfigError, "requires a 2D NAND cantilever"):
            load_case(self.write_case(elasticity_3d))

    def test_rejects_malformed_heat_load_cases(self):
        base = json.loads((ROOT / "cases/heat-two-source-cases-2d.json").read_text())
        invalid = []
        bad_weight = json.loads(json.dumps(base))
        bad_weight["load"]["cases"][0]["weight"] = 0.2
        invalid.append((bad_weight, "weights must sum to one"))
        bad_response = json.loads(json.dumps(base))
        bad_response["response"]["type"] = "mean_temperature"
        bad_response["response"]["region"] = {
            "name": "heater", "x_min": 0.25, "x_max": 0.75,
            "y_min": 0.25, "y_max": 0.75,
        }
        invalid.append((bad_response, "currently requires a thermal_compliance"))
        mixed_top_level = json.loads(json.dumps(base))
        mixed_top_level["load"]["source_regions"] = []
        invalid.append((mixed_top_level, "either heat load.cases"))
        bad_bounds = json.loads(json.dumps(base))
        bad_bounds["load"]["cases"][0]["source_regions"][0]["bounds"]["x"] = [0.9, 0.6]
        invalid.append((bad_bounds, r"ordered inside \[0, 1\]"))
        for case, message in invalid:
            with self.subTest(message=message):
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case(case))

    def test_rejects_invalid_elasticity_load_case_combinations(self):
        base = json.loads(
            (ROOT / "cases/elasticity-two-load-cantilever-2d.json").read_text()
        )
        invalid_cases = []
        bad_weights = json.loads(json.dumps(base))
        bad_weights["load"]["cases"][0]["weight"] = 0.25
        invalid_cases.append((bad_weights, "weights must sum to one"))
        duplicate_names = json.loads(json.dumps(base))
        duplicate_names["load"]["cases"][1]["name"] = "upper-edge"
        invalid_cases.append((duplicate_names, "unique identifier"))
        mixed_loads = json.loads(json.dumps(base))
        mixed_loads["load"]["vertical_traction"] = -1.0
        invalid_cases.append((mixed_loads, "either load.cases"))
        malformed_3d_patch = json.loads(
            (ROOT / "cases/elasticity-two-load-cantilever-3d.json").read_text()
        )
        malformed_3d_patch["load"]["cases"][0]["patch"].pop("center_z")
        invalid_cases.append((malformed_3d_patch, "patch must contain center_y, center_z"))
        for case, message in invalid_cases:
            with self.subTest(message=message):
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case(case))

    def test_rejects_3d_heat_realization_that_does_not_match_configured_sink_patch(self):
        case = json.loads(
            (ROOT / "cases/heat-volume-to-sink-3d-realization.json").read_text()
        )
        case["realization"]["attachments"][0]["ranges"]["y"] = [0.0, 0.5]
        with self.assertRaisesRegex(CaseConfigError, "match load.sink_patch_3d"):
            load_case(self.write_case(case))

    def test_rejects_3d_realization_without_support_or_matching_load_patch(self):
        support = {"name": "clamp-left", "kind": "support", "face": "x_min",
                   "ranges": {"y": [0.0, 1.0], "z": [0.0, 1.0]}}
        load = {"name": "centered-load", "kind": "load", "face": "x_max",
                "ranges": {"y": [0.4, 0.6], "z": [0.4, 0.6]}}
        invalid = (
            [support],
            [dict(support, ranges={"y": [0.0, 0.5], "z": [0.0, 1.0]}), load],
            [support, dict(load, ranges={"y": [0.3, 0.7], "z": [0.4, 0.6]})],
            [support, dict(load, face="y_max")],
        )
        for attachments in invalid:
            with self.subTest(attachments=attachments):
                with self.assertRaisesRegex(CaseConfigError, "realization"):
                    load_case(self.write_case({
                        "name": "invalid-realization-3d",
                        "dimension": 3,
                        "mesh": {"type": "generated_box", "nx": 8, "ny": 8,
                                 "nz": 8, "width": 2.0, "height": 1.0,
                                 "depth": 1.0},
                        "realization": {"enabled": True,
                                        "attachments": attachments},
                    }))

    def test_rejects_invalid_realization_scope_or_tags(self):
        valid_support = {
            "name": "clamp-left", "kind": "support", "side": "left",
            "start": 0, "end": 1,
        }
        valid_load = {
            "name": "traction-right", "kind": "load", "side": "right",
            "start": 0, "end": 1,
        }
        invalid = (
            {"enabled": True, "attachments": []},
            {"enabled": True, "attachments": [valid_support]},
            {"enabled": True, "attachments": [
                valid_support,
                {"name": "bad", "kind": "load", "side": "right",
                 "start": 0, "end": 2},
            ]},
            {"enabled": True, "attachments": [
                valid_support, valid_load,
                {"name": "overlap", "kind": "load", "side": "right",
                 "start": 1, "end": 1},
            ]},
            {"enabled": True, "attachments": [
                {"name": "bad", "kind": "force", "side": "left",
                 "start": 0, "end": 1}, valid_load,
            ]},
            {"enabled": True, "attachments": [
                {"name": "partial-clamp", "kind": "support", "side": "left",
                 "start": 0, "end": 0}, valid_load,
            ]},
            {"enabled": True, "attachments": [
                {"name": "wrong-side-clamp", "kind": "support", "side": "top",
                 "start": 0, "end": 3}, valid_load,
            ]},
            {"enabled": True, "attachments": [
                valid_support,
                {"name": "wrong-side-load", "kind": "load", "side": "bottom",
                 "start": 0, "end": 3},
            ]},
            {"enabled": True, "threshold": 1.1,
             "attachments": [valid_support, valid_load]},
        )
        for realization in invalid:
            with self.subTest(realization=realization):
                with self.assertRaisesRegex(CaseConfigError, "realization"):
                    load_case(self.write_case({
                        "name": "invalid-realization",
                        "mesh": {"nx": 4, "ny": 2, "width": 2.0, "height": 1.0},
                        "realization": realization,
                    }))

        for physics, dimension, benchmark in (
            ("heat", 2, "volume_to_sink"),
            ("elasticity", 3, "cantilever"),
        ):
            mesh = {
                "type": "generated_box" if dimension == 3 else "generated_rectangle",
                "nx": 4, "ny": 2,
                "width": 1.0 if physics == "heat" else
                         (3.0 if benchmark == "mbb_half" else 2.0),
                "height": 1.0,
            }
            if dimension == 3:
                mesh.update({"nz": 2, "depth": 1.0})
            with self.subTest(physics=physics, dimension=dimension,
                              benchmark=benchmark):
                with self.assertRaisesRegex(CaseConfigError, "realization"):
                    load_case(self.write_case({
                        "name": "unsupported-realization",
                        "physics": physics,
                        "benchmark": benchmark,
                        "dimension": dimension,
                        "mesh": mesh,
                        "realization": {"enabled": True,
                                        "attachments": [valid_support, valid_load]},
                    }))

    def test_accepts_half_mbb_realization_with_builtin_corner_conditions(self):
        case = load_case(self.write_case({
            "name": "mbb-solid-realization",
            "physics": "elasticity",
            "benchmark": "mbb_half",
            "dimension": 2,
            "mesh": {
                "type": "generated_rectangle",
                "nx": 8, "ny": 4, "width": 3.0, "height": 1.0,
            },
            "realization": {"enabled": True, "attachments": []},
        }))
        self.assertTrue(case["realization"]["enabled"])
        self.assertEqual(case["benchmark"], "mbb_half")
        self.assertEqual(case["realization"]["attachments"], [])

    def test_accepts_q2_half_mbb_solid_reanalysis(self):
        data = {
            "name": "mbb-q2-solid-realization",
            "physics": "elasticity",
            "benchmark": "mbb_half",
            "dimension": 2,
            "mesh": {
                "type": "generated_rectangle", "nx": 60, "ny": 20,
                "width": 3.0, "height": 1.0,
            },
            "realization": {
                "enabled": True,
                "solid_polynomial_degree": 2,
                "solid_refinement_level": 1,
                "attachments": [],
            },
        }
        case = load_case(self.write_case(data))
        self.assertEqual(case["realization"]["solid_polynomial_degree"], 2)
        self.assertEqual(case["realization"]["solid_refinement_level"], 1)

    def test_accepts_level_two_half_mbb_solid_refinement_without_changing_design_mesh(self):
        data = {
            "name": "mbb-level-two-solid-refinement",
            "physics": "elasticity",
            "benchmark": "mbb_half",
            "dimension": 2,
            "mesh": {
                "type": "generated_rectangle", "nx": 60, "ny": 20,
                "width": 3.0, "height": 1.0,
            },
            "realization": {
                "enabled": True,
                "solid_polynomial_degree": 2,
                "solid_refinement_level": 2,
                "attachments": [],
            },
        }
        case = load_case(self.write_case(data))
        self.assertEqual(case["realization"]["solid_refinement_level"], 2)
        self.assertEqual(case["mesh"]["effective_subdivisions"], [60, 20])

    def test_rejects_q2_solid_reanalysis_outside_half_mbb(self):
        data = json.loads((ROOT / "cases/mbb-realized-q1-60x20.json").read_text())
        data["benchmark"] = "cantilever"
        data["mesh"]["width"] = 2.0
        data["realization"]["solid_polynomial_degree"] = 2
        with self.assertRaisesRegex(CaseConfigError, "only for half-MBB"):
            load_case(self.write_case(data))

    def test_accepts_level_three_q1_half_mbb_solid_refinement(self):
        data = json.loads((ROOT / "cases/mbb-realized-q1-60x20.json").read_text())
        data["realization"]["solid_refinement_level"] = 3
        case = load_case(self.write_case(data))
        self.assertEqual(case["realization"]["solid_refinement_level"], 3)
        self.assertEqual(case["mesh"]["effective_subdivisions"], [60, 20])

    def test_accepts_level_four_q1_half_mbb_solid_refinement(self):
        data = json.loads((ROOT / "cases/mbb-realized-q1-60x20.json").read_text())
        data["realization"]["solid_refinement_level"] = 4
        case = load_case(self.write_case(data))
        self.assertEqual(case["realization"]["solid_refinement_level"], 4)
        self.assertEqual(case["mesh"]["effective_subdivisions"], [60, 20])

    def test_rejects_level_three_q2_half_mbb_assembled_solid(self):
        data = json.loads((ROOT / "cases/mbb-realized-q1-60x20.json").read_text())
        data["realization"]["solid_polynomial_degree"] = 2
        data["realization"]["solid_refinement_level"] = 3
        with self.assertRaisesRegex(CaseConfigError, "assembled-matrix memory limit"):
            load_case(self.write_case(data))

    def test_rejects_solid_refinement_above_level_four(self):
        data = json.loads((ROOT / "cases/mbb-realized-q1-60x20.json").read_text())
        data["realization"]["solid_refinement_level"] = 5
        with self.assertRaisesRegex(CaseConfigError, "solid_refinement_level"):
            load_case(self.write_case(data))

    def test_rejects_user_side_attachments_for_half_mbb_realization(self):
        with self.assertRaisesRegex(CaseConfigError, "attachments must be empty"):
            load_case(self.write_case({
                "name": "mbb-side-attachment-invalid",
                "physics": "elasticity",
                "benchmark": "mbb_half",
                "dimension": 2,
                "mesh": {
                    "type": "generated_rectangle",
                    "nx": 8, "ny": 4, "width": 3.0, "height": 1.0,
                },
                "realization": {
                    "enabled": True,
                    "attachments": [{
                        "name": "fake-load-strip", "kind": "load",
                        "side": "right", "start": 0, "end": 1,
                    }],
                },
            }))

    def test_accepts_one_field_sensitivity_filtering(self):
        case = load_case(self.write_case({
            "name": "sensitivity-filter",
            "optimization": {"design_filter": "one_field_sensitivity"},
        }))
        self.assertEqual(case["optimization"]["design_filter"],
                         "one_field_sensitivity")

    def test_accepts_identity_design_mapping_without_filter_radius(self):
        case = load_case(self.write_case({
            "name": "identity-design-mapping",
            "optimization": {"design_filter": "identity"},
        }))
        self.assertEqual(case["optimization"]["design_filter"], "identity")
        self.assertEqual(case["optimization"]["filter_radius"], 0.0)

    def test_identity_design_mapping_requires_zero_filter_radius(self):
        with self.assertRaisesRegex(CaseConfigError, "filter_radius=0"):
            load_case(self.write_case({
                "name": "invalid-identity-design-mapping",
                "optimization": {"design_filter": "identity",
                                 "filter_radius": 0.15},
            }))

    def test_accepts_three_field_choice_for_schema_resolution(self):
        case = load_case(self.write_case({
            "name": "projected-filter",
            "optimization": {
                "design_filter": "three_field_projected",
                "projection_threshold": 0.45,
                "projection_beta": 1.0,
                "projection_beta_final": 8.0,
                "projection_beta_continuation_iterations": 20,
            },
        }))
        self.assertEqual(case["optimization"]["design_filter"],
                         "three_field_projected")
        self.assertEqual(case["optimization"]["projection_threshold"], 0.45)
        self.assertEqual(case["optimization"]["projection_beta_final"], 8.0)

    def test_accepts_robust_projection_settings(self):
        case = load_case(self.write_case({
            "name": "robust-projection",
            "optimization": {
                "design_filter": "three_field_projected",
                "projection_mode": "robust_three_field",
                "projection_threshold": 0.5,
                "projection_threshold_offset": 0.1,
            },
        }))
        self.assertEqual(case["optimization"]["projection_mode"],
                         "robust_three_field")

        self.assertEqual(case["outputs"]["projection_field"], "intermediate")

    def test_projection_output_field_requires_robust_mapping(self):
        for field in ("eroded", "intermediate", "dilated"):
            raw = {"name": "projection-report", "outputs": {"projection_field": field}}
            with self.assertRaisesRegex(CaseConfigError, "projection_field"):
                load_case(self.write_case(raw))
            raw["optimization"] = {"design_filter": "three_field_projected",
                                   "projection_mode": "robust_three_field"}
            self.assertEqual(load_case(self.write_case(raw))["outputs"]["projection_field"], field)
        for invalid in ("nominal", False, None, []):
            raw["outputs"]["projection_field"] = invalid
            with self.assertRaisesRegex(CaseConfigError, "projection_field"):
                load_case(self.write_case(raw))

    def test_accepts_gradient_and_phase_field_regularization(self):
        for method in ("gradient", "double_well", "phase_field"):
            with self.subTest(method=method):
                case = load_case(self.write_case({
                    "name": "regularized-design",
                    "optimization": {
                        "regularization_type": method,
                        "regularization_weight": 0.2,
                        "regularization_length_scale": 0.35,
                    },
                }))
                self.assertEqual(case["optimization"]["regularization_type"], method)

    def test_rejects_invalid_density_regularization_settings(self):
        invalid = (
            {"regularization_type": "magic"},
            {"regularization_type": "gradient"},
            {"regularization_type": "phase_field", "regularization_weight": 0.0},
            {"regularization_type": "double_well", "regularization_weight": -1.0},
            {"regularization_type": "gradient", "regularization_weight": 0.2,
             "regularization_length_scale": 0.0},
            {"regularization_type": "none", "regularization_weight": 0.2},
            {"regularization_type": "gradient", "regularization_weight": 0.2,
             "regularization_weight_final": 0.3},
            {"regularization_type": "gradient", "regularization_weight": 0.2,
             "regularization_weight_final": 0.0, "regularization_continuation_iterations": 2},
            {"regularization_type": "none", "regularization_continuation_iterations": 2},
            {"regularization_type": "gradient", "regularization_weight": 0.2,
             "regularization_continuation_iterations": -1},
        )
        for settings in invalid:
            with self.subTest(settings=settings):
                with self.assertRaisesRegex(CaseConfigError, "regularization"):
                    load_case(self.write_case({
                        "name": "invalid-density-regularization",
                        "optimization": settings,
                    }))

    def test_regularization_weight_continuation(self):
        case = load_case(self.write_case({
            "name": "regularization-continuation",
            "optimization": {"regularization_type": "phase_field",
                             "regularization_weight": 0.1,
                             "regularization_weight_final": 0.3,
                             "regularization_continuation_iterations": 4},
        }))
        self.assertEqual(case["optimization"]["regularization_weight_final"], 0.3)
        self.assertEqual(case["optimization"]["regularization_continuation_iterations"], 4)

    def test_rejects_unknown_design_filter(self):
        with self.assertRaisesRegex(CaseConfigError, "design_filter"):
            load_case(self.write_case({
                "name": "unknown-filter",
                "optimization": {"design_filter": "magic_filter"},
            }))

    def test_rejects_invalid_projection_settings(self):
        invalid = (
            {"projection_threshold": 0.0},
            {"projection_threshold": 1.0},
            {"projection_beta": 0.0},
            {"projection_beta_final": -2.0,
             "projection_beta_continuation_iterations": 3},
            {"projection_beta": 1.0, "projection_beta_final": 4.0},
            {"projection_beta_continuation_iterations": -1},
        )
        for settings in invalid:
            with self.subTest(settings=settings):
                with self.assertRaisesRegex(CaseConfigError, "projection"):
                    load_case(self.write_case({
                        "name": "invalid-projection",
                        "optimization": settings,
                    }))

    def test_rejects_invalid_robust_projection_settings(self):
        invalid = (
            {"projection_mode": "robust"},
            {"design_filter": "two_field_density",
             "projection_mode": "robust_three_field"},
            {"design_filter": "three_field_projected",
             "projection_mode": "robust_three_field",
             "projection_threshold": 0.95,
             "projection_threshold_offset": 0.1},
            {"design_filter": "three_field_projected",
             "projection_mode": "robust_three_field",
             "projection_threshold_offset": 0.0},
        )
        for settings in invalid:
            with self.subTest(settings=settings):
                with self.assertRaisesRegex(CaseConfigError, "projection"):
                    load_case(self.write_case({
                        "name": "invalid-robust-projection",
                        "optimization": settings,
                    }))

    def test_accepts_heat_case_and_thermal_inputs(self):
        path = self.write_case(
            {
                "name": "heat-sink",
                "physics": "heat",
                "mesh": {"nx": 8, "ny": 4, "width": 1.0, "height": 1.0},
                "material": {"thermal_conductivity": 2.5},
                "load": {"heat_source": 3.0},
                "response": {
                    "type": "mean_temperature",
                    "region": {
                        "name": "hot-side",
                        "x_min": 0.5,
                        "x_max": 1.0,
                        "y_min": 0.0,
                        "y_max": 1.0,
                    },
                },
            }
        )
        case = load_case(path)
        self.assertEqual(case["physics"], "heat")
        self.assertEqual(case["material"]["thermal_conductivity"], 2.5)
        self.assertEqual(case["load"]["heat_source"], 3.0)
        self.assertEqual(case["response"]["type"], "mean_temperature")
        self.assertEqual(case["response"]["region"]["name"], "hot-side")

    def test_resolves_and_accepts_heat_source_regions_in_2d_and_3d(self):
        self.assertEqual(
            load_case(self.write_case({"name": "default-source-regions"}))
            ["load"]["source_regions"],
            [],
        )
        cases = (
            ({"name": "heater", "bounds": {"x": [0.2, 0.4],
                                              "y": [0.3, 0.8]},
              "intensity": 2.5}, 2),
            ({"name": "heater", "bounds": {"x": [0.2, 0.4],
                                              "y": [0.3, 0.8],
                                              "z": [0.1, 0.9]},
              "intensity": 2.5}, 3),
        )
        for region, dimension in cases:
            data = {
                "name": f"heat-source-{dimension}d",
                "physics": "heat",
                "dimension": dimension,
                "mesh": ({"nx": 8, "ny": 4, "width": 1.0, "height": 1.0}
                         if dimension == 2 else
                         {"type": "generated_box", "nx": 4, "ny": 4,
                          "nz": 4, "width": 1.0, "height": 1.0, "depth": 1.0}),
                "load": {"source_regions": [region]},
            }
            with self.subTest(dimension=dimension):
                case = load_case(self.write_case(data))
                self.assertEqual(case["load"]["source_regions"], [region])

    def test_resolves_sampled_heat_source_path_relative_to_case(self):
        case_path = self.write_case({
            "name": "sampled-heat-source", "physics": "heat",
            "benchmark": "volume_to_sink",
            "load": {"sampled_source": "placeholder.csv"},
        })
        csv_path = case_path.with_name(case_path.stem + "-samples.csv")
        csv_path.write_text("0,1\n2,3\n", encoding="utf-8")
        self.addCleanup(csv_path.unlink, missing_ok=True)
        case_data = json.loads(case_path.read_text(encoding="utf-8"))
        case_data["load"]["sampled_source"] = csv_path.name
        case_path.write_text(json.dumps(case_data), encoding="utf-8")
        case = load_case(case_path)
        self.assertEqual(case["load"]["sampled_source"], csv_path.name)

    def test_accepts_layered_sampled_heat_source_on_3d_box(self):
        case_path = self.write_case({
            "name": "sampled-heat-source-3d", "physics": "heat",
            "benchmark": "volume_to_sink", "dimension": 3,
            "mesh": {"type": "generated_box", "nx": 2, "ny": 2, "nz": 2,
                     "width": 1.0, "height": 1.0, "depth": 1.0},
            "load": {"sampled_source": "placeholder.csv"},
        })
        csv_path = case_path.with_name(case_path.stem + "-samples.csv")
        csv_path.write_text("0,1\n2,3\n\n4,5\n6,7\n", encoding="utf-8")
        self.addCleanup(csv_path.unlink, missing_ok=True)
        case_data = json.loads(case_path.read_text(encoding="utf-8"))
        case_data["load"]["sampled_source"] = csv_path.name
        case_path.write_text(json.dumps(case_data), encoding="utf-8")
        case = load_case(case_path)
        self.assertEqual(case["dimension"], 3)
        self.assertEqual(case["load"]["sampled_source"], csv_path.name)

    def test_accepts_sampled_sources_on_individual_heat_load_cases(self):
        case_path = self.write_case({
            "name": "sampled-load-cases", "physics": "heat",
            "benchmark": "volume_to_sink",
            "load": {"cases": [
                {"name": "left", "weight": 0.5, "heat_source": 1.0,
                 "source_regions": [], "sampled_source": "left.csv"},
                {"name": "right", "weight": 0.5, "heat_source": 1.0,
                 "source_regions": [], "sampled_source": "right.csv"},
            ]},
        })
        case_path.with_name("left.csv").write_text("0,1\n2,3\n", encoding="utf-8")
        case_path.with_name("right.csv").write_text("3,2\n1,0\n", encoding="utf-8")
        self.addCleanup(case_path.with_name("left.csv").unlink, missing_ok=True)
        self.addCleanup(case_path.with_name("right.csv").unlink, missing_ok=True)
        case = load_case(case_path)
        self.assertEqual(case["load"]["cases"][0]["sampled_source"], "left.csv")
        self.assertEqual(case["load"]["cases"][1]["sampled_source"], "right.csv")

    def test_accepts_3d_sampled_sources_on_individual_heat_load_cases(self):
        case_path = self.write_case({
            "name": "sampled-load-cases-3d", "physics": "heat",
            "benchmark": "volume_to_sink", "dimension": 3,
            "mesh": {"type": "generated_box", "nx": 2, "ny": 2, "nz": 2,
                     "width": 1.0, "height": 1.0, "depth": 1.0},
            "load": {"cases": [
                {"name": "left", "weight": 0.5, "heat_source": 1.0,
                 "source_regions": [], "sampled_source": "left.csv"},
                {"name": "right", "weight": 0.5, "heat_source": 1.0,
                 "source_regions": [], "sampled_source": "right.csv"},
            ]},
        })
        case_path.with_name("left.csv").write_text(
            "0,1\n2,3\n\n4,5\n6,7\n", encoding="utf-8")
        case_path.with_name("right.csv").write_text(
            "3,2\n1,0\n\n7,6\n5,4\n", encoding="utf-8")
        self.addCleanup(case_path.with_name("left.csv").unlink, missing_ok=True)
        self.addCleanup(case_path.with_name("right.csv").unlink, missing_ok=True)
        case = load_case(case_path)
        self.assertEqual(case["load"]["cases"][0]["sampled_source"], "left.csv")
        self.assertEqual(case["load"]["cases"][1]["sampled_source"], "right.csv")

    def test_rejects_invalid_per_case_sampled_heat_source(self):
        case_path = self.write_case({
            "name": "bad-sampled-load-case", "physics": "heat",
            "benchmark": "volume_to_sink",
            "load": {"cases": [
                {"name": "left", "weight": 0.5, "heat_source": 1.0,
                 "source_regions": [{"name": "__sampled_grid",
                                     "bounds": {"x": [0, 1], "y": [0, 1]},
                                     "intensity": 1}],
                 "sampled_source": "left.csv"},
                {"name": "right", "weight": 0.5, "heat_source": 1.0,
                 "source_regions": [], "sampled_source": "right.csv"},
            ]},
        })
        case_path.with_name("left.csv").write_text("0,1\n2,3\n", encoding="utf-8")
        case_path.with_name("right.csv").write_text("3,2\n1,0\n", encoding="utf-8")
        self.addCleanup(case_path.with_name("left.csv").unlink, missing_ok=True)
        self.addCleanup(case_path.with_name("right.csv").unlink, missing_ok=True)
        with self.assertRaisesRegex(CaseConfigError, "reserved name"):
            load_case(case_path)

    def test_rejects_invalid_sampled_heat_sources(self):
        def write_samples(content):
            case_path = self.write_case({
                "name": "sampled-source-validation", "physics": "heat",
                "benchmark": "volume_to_sink",
                "load": {"sampled_source": "placeholder.csv"},
            })
            csv_path = case_path.with_name(case_path.stem + "-samples.csv")
            csv_path.write_text(content, encoding="utf-8")
            self.addCleanup(csv_path.unlink, missing_ok=True)
            case_data = json.loads(case_path.read_text(encoding="utf-8"))
            case_data["load"]["sampled_source"] = csv_path.name
            case_path.write_text(json.dumps(case_data), encoding="utf-8")
            return case_path

        with self.assertRaisesRegex(CaseConfigError, "cannot read"):
            load_case(self.write_case({
                "name": "missing-sampled-source", "physics": "heat",
                "load": {"sampled_source": "missing.csv"},
            }))
        for contents, message in (
            ("1\n2\n", "at least 2 rows and 2 columns"),
            ('"1",2\n3,4\n', "quoted fields"),
            ("1,2\n3\n", "equal lengths"),
            ("1,nan\n3,4\n", "finite and nonnegative"),
            ("1,-2\n3,4\n", "finite and nonnegative"),
            ("1,2\n3,4,5\n", "equal lengths"),
        ):
            with self.subTest(contents=contents):
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(write_samples(contents))
        large = ",".join("1" for _ in range(65)) + "\n"
        large += (",".join("1" for _ in range(65)) + "\n") * 64
        with self.assertRaisesRegex(CaseConfigError, "at most 4096"):
            load_case(write_samples(large))
        with self.assertRaisesRegex(CaseConfigError, "2D heat"):
            load_case(self.write_case({
                "name": "elasticity-sampled-source",
                "load": {"sampled_source": "samples.csv"},
            }))

    def test_rejects_invalid_heat_source_regions(self):
        base_region = {
            "name": "heater",
            "bounds": {"x": [0.2, 0.4], "y": [0.3, 0.8]},
            "intensity": 2.5,
        }
        invalid = (
            ("not-a-list", "load.source_regions must be a list"),
            ([dict(base_region, intensity=0.0)], "positive and finite"),
            ([dict(base_region, intensity=float("inf"))], "positive and finite"),
            ([dict(base_region, name=" ")], "non-empty and unique"),
            ([base_region, dict(base_region)], "non-empty and unique"),
            ([dict(base_region, bounds={"x": [0.2, 0.4], "z": [0.3, 0.8]})],
             "bounds must contain exactly the axes x, y"),
            ([dict(base_region, bounds={"x": [0.4, 0.4], "y": [0.3, 0.8]})],
             "ordered interval"),
            ([dict(base_region, bounds={"x": [-0.1, 0.4], "y": [0.3, 0.8]})],
             "ordered interval"),
            ([dict(base_region, bounds={"x": [0.2, 0.4], "y": [0.3, 1.1]})],
             "ordered interval"),
        )
        for regions, message in invalid:
            with self.subTest(regions=regions):
                data = {"name": "invalid-source-region", "physics": "heat",
                        "load": {"source_regions": regions}}
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case(data))
        with self.assertRaisesRegex(CaseConfigError, "heat only"):
            load_case(self.write_case({
                "name": "elasticity-source-region",
                "load": {"source_regions": [base_region]},
            }))
        region_3d_missing_z = dict(base_region)
        with self.assertRaisesRegex(CaseConfigError, "axes x, y, z"):
            load_case(self.write_case({
                "name": "heat-3d-source-missing-z", "physics": "heat",
                "dimension": 3,
                "mesh": {"type": "generated_box", "nx": 4, "ny": 4,
                         "nz": 4, "width": 1.0, "height": 1.0, "depth": 1.0},
                "load": {"source_regions": [region_3d_missing_z]},
            }))

    def test_rejects_3d_region_bounds_on_a_2d_case(self):
        with self.assertRaisesRegex(CaseConfigError, "z bounds require dimension 3"):
            load_case(self.write_case({
                "name": "heat-2d-with-z-region",
                "physics": "heat",
                "response": {
                    "type": "mean_temperature",
                    "region": {"name": "hot", "x_min": 0.0, "x_max": 1.0,
                               "y_min": 0.0, "y_max": 1.0,
                               "z_min": 0.2, "z_max": 0.8},
                },
            }))

    def test_accepts_3d_generated_box_case(self):
        case = load_case(
            self.write_case(
                {
                    "name": "heat-cube",
                    "physics": "heat",
                    "dimension": 3,
                    "mesh": {
                        "type": "generated_box",
                        "nx": 4,
                        "ny": 3,
                        "nz": 2,
                        "width": 1.0,
                        "height": 1.0,
                        "depth": 1.0,
                    },
                }
            )
        )
        self.assertEqual(case["dimension"], 3)
        self.assertEqual(case["mesh"]["type"], "generated_box")
        self.assertEqual(case["mesh"]["nz"], 2)
        self.assertEqual(case["mesh"]["depth"], 1.0)

    def test_rejects_3d_box_without_depth_subdivisions(self):
        with self.assertRaisesRegex(CaseConfigError, "mesh.nz"):
            load_case(
                self.write_case(
                    {
                        "name": "incomplete-box",
                        "physics": "heat",
                        "dimension": 3,
                        "mesh": {
                            "type": "generated_box",
                            "width": 1.0,
                            "height": 1.0,
                            "depth": 1.0,
                        },
                    }
                )
            )

    def test_accepts_3d_matrix_free_and_mean_temperature(self):
        base = {
            "name": "heat-cube-mean-temperature",
            "physics": "heat",
            "dimension": 3,
            "mesh": {
                "type": "generated_box",
                "nx": 2,
                "ny": 2,
                "nz": 2,
                "width": 1.0,
                "height": 1.0,
                "depth": 1.0,
            },
        }
        matrix_free = {**base, "linear_solver": "CGJacobi",
                       "operator_representation": "matrix_free"}
        case = load_case(self.write_case(matrix_free))
        self.assertEqual(case["operator_representation"], "matrix_free")

        mean_temperature = {
            **base,
            "response": {
                "type": "mean_temperature",
                "region": {
                    "name": "hot",
                    "x_min": 0.5,
                    "x_max": 1.0,
                    "y_min": 0.0,
                    "y_max": 1.0,
                    "z_min": 0.25,
                    "z_max": 0.75,
                },
            },
        }
        mean_temperature_case = load_case(self.write_case(mean_temperature))
        self.assertEqual(
            mean_temperature_case["response"]["region"]["z_min"], 0.25
        )
        self.assertEqual(
            mean_temperature_case["response"]["region"]["z_max"], 0.75
        )

    def test_accepts_3d_elasticity_matrix_free_cantilever(self):
        case = load_case(self.write_case({
            "name": "elastic-cube-mf",
            "physics": "elasticity",
            "dimension": 3,
            "benchmark": "cantilever",
            "mesh": {"type": "generated_box", "nx": 2, "ny": 1, "nz": 1,
                     "width": 2.0, "height": 1.0, "depth": 1.0},
            "linear_solver": "CGJacobi",
            "operator_representation": "matrix_free",
        }))
        self.assertEqual(case["operator_representation"], "matrix_free")
        self.assertEqual(case["load"]["patch"], {
            "center_y": 0.5, "center_z": 0.5,
            "width_y": 0.2, "width_z": 0.2,
        })

    def test_rejects_3d_load_patch_outside_the_end_face(self):
        with self.assertRaisesRegex(CaseConfigError, "load.patch"):
            load_case(self.write_case({
                "name": "off-face-load",
                "physics": "elasticity",
                "dimension": 3,
                "benchmark": "cantilever",
                "mesh": {"type": "generated_box", "nx": 4, "ny": 4, "nz": 4,
                         "width": 2.0, "height": 1.0, "depth": 1.0},
                "load": {"patch": {"center_y": 0.95, "width_y": 0.2}},
            }))

    def test_rejects_3d_half_mbb_until_a_3d_support_model_exists(self):
        with self.assertRaisesRegex(CaseConfigError, "3D MBB elasticity"):
            load_case(
                self.write_case(
                    {
                        "name": "mbb-cube",
                        "physics": "elasticity",
                        "benchmark": "mbb_half",
                        "dimension": 3,
                        "mesh": {
                            "type": "generated_box",
                            "nx": 4,
                            "ny": 2,
                            "nz": 2,
                            "width": 3.0,
                            "height": 1.0,
                            "depth": 1.0,
                        },
                    }
                )
            )

    def test_heat_defaults_to_thermal_compliance_response(self):
        case = load_case(
            self.write_case(
                {
                    "name": "heat-default",
                    "physics": "heat",
                    "mesh": {"width": 1.0, "height": 1.0},
                }
            )
        )
        self.assertEqual(case["response"]["type"], "thermal_compliance")

    def test_rejects_elasticity_stiffness_floor_override_for_heat(self):
        with self.assertRaisesRegex(CaseConfigError, "elasticity-only"):
            load_case(
                self.write_case(
                    {
                        "name": "heat-stiffness-floor-override",
                        "physics": "heat",
                        "mesh": {"width": 1.0, "height": 1.0},
                        "optimization": {"minimum_stiffness_ratio": 0.02},
                    }
                )
            )

    def test_heat_accepts_case_selectable_conductivity_floor(self):
        case = load_case(
            self.write_case(
                {
                    "name": "heat-conductivity-floor",
                    "physics": "heat",
                    "mesh": {"width": 1.0, "height": 1.0},
                    "optimization": {"minimum_conductivity_ratio": 0.025},
                }
            )
        )
        self.assertEqual(case["optimization"]["minimum_conductivity_ratio"], 0.025)

    def test_rejects_heat_conductivity_floor_override_for_elasticity(self):
        with self.assertRaisesRegex(CaseConfigError, "heat-only"):
            load_case(
                self.write_case(
                    {
                        "name": "elasticity-conductivity-floor-override",
                        "optimization": {"minimum_conductivity_ratio": 0.025},
                    }
                )
            )

    def test_accepts_mbb_half_beam_reference_case(self):
        case = load_case(
            self.write_case(
                {
                    "name": "mbb-reference",
                    "physics": "elasticity",
                    "benchmark": "mbb_half",
                    "mesh": {"nx": 60, "ny": 20, "width": 3.0, "height": 1.0},
                    "load": {"point_force": -1.0},
                    "optimization": {
                        "volume_fraction": 0.5,
                        "iterations": 500,
                        "filter_radius": 0.075,
                        "move_limit": 0.2,
                        "penalty": 3.0,
                        "minimum_density": 0.0,
                        "minimum_stiffness_ratio": 1e-9,
                        "change_tolerance": 0.01,
                    },
                }
            )
        )
        self.assertEqual(case["benchmark"], "mbb_half")
        self.assertEqual(case["mesh"]["width"], 3.0)
        self.assertEqual(case["mesh"]["nx"], 60)
        self.assertEqual(case["load"]["point_force"], -1.0)
        self.assertEqual(case["optimization"]["volume_fraction"], 0.5)
        self.assertEqual(case["optimization"]["penalty"], 3.0)
        self.assertEqual(case["optimization"]["minimum_density"], 0.0)
        self.assertEqual(case["optimization"]["minimum_stiffness_ratio"], 1e-9)
        self.assertEqual(case["optimization"]["change_tolerance"], 0.01)

    def test_accepts_full_domain_mbb_style_adaptation(self):
        case = load_case(
            self.write_case({
                "name": "full-mbb-adaptation",
                "physics": "elasticity",
                "benchmark": "mbb_full",
                "dimension": 2,
                "mesh": {"type": "generated_rectangle", "nx": 12, "ny": 4,
                         "width": 3.0, "height": 1.0},
                "load": {"point_force": -1.0},
                "realization": {"enabled": False},
            })
        )
        self.assertEqual(case["benchmark"], "mbb_full")
        self.assertEqual(case["load"]["point_force"], -1.0)

    def test_accepts_full_domain_mbb_realization(self):
        case = load_case(
            self.write_case({
                "name": "full-mbb-adaptation-realization",
                "physics": "elasticity",
                "benchmark": "mbb_full",
                "dimension": 2,
                "mesh": {"type": "generated_rectangle", "nx": 12, "ny": 4,
                         "width": 3.0, "height": 1.0},
                "load": {"point_force": -1.0},
                "realization": {"enabled": True},
            })
        )
        self.assertTrue(case["realization"]["enabled"])
        self.assertEqual(case["realization"]["attachments"], [])

    def test_full_domain_mbb_center_load_requires_even_nx(self):
        with self.assertRaisesRegex(CaseConfigError, "even mesh.nx"):
            load_case(
                self.write_case({
                    "name": "full-mbb-odd-grid",
                    "physics": "elasticity",
                    "benchmark": "mbb_full",
                    "dimension": 2,
                    "mesh": {"type": "generated_rectangle", "nx": 11, "ny": 4,
                             "width": 3.0, "height": 1.0},
                    "load": {"point_force": -1.0},
                    "realization": {"enabled": False},
                })
            )

    def test_accepts_case_selectable_simp_penalty(self):
        case = load_case(
            self.write_case({"name": "simp-penalty", "optimization": {
                "penalty": 4.5, "penalty_final": 5.0,
                "penalty_continuation_iterations": 20,
            }})
        )
        self.assertEqual(case["optimization"]["penalty"], 4.5)
        self.assertEqual(case["optimization"]["penalty_final"], 5.0)
        self.assertEqual(case["optimization"]["penalty_continuation_iterations"], 20)

    def test_rejects_nonpositive_simp_penalty(self):
        for penalty in (0.0, -1.0):
            with self.subTest(penalty=penalty):
                path = self.write_case(
                    {"name": "invalid-simp-penalty", "optimization": {"penalty": penalty}}
                )
                with self.assertRaisesRegex(CaseConfigError, "optimization.penalty"):
                    load_case(path)

    def test_rejects_invalid_simp_continuation(self):
        invalid_settings = (
            {"penalty_final": 4.0},
            {"penalty_continuation_iterations": -1},
            {"penalty_continuation_iterations": True},
        )
        for settings in invalid_settings:
            with self.subTest(settings=settings):
                path = self.write_case({
                    "name": "invalid-simp-schedule",
                    "optimization": {"penalty": 2.0, **settings},
                })
                with self.assertRaisesRegex(CaseConfigError, "penalty"):
                    load_case(path)

    def test_validates_ramp_material_interpolation(self):
        case = load_case(self.write_case({
            "name": "ramp-case",
            "optimization": {
                "material_interpolation": "RAMP",
                "ramp_parameter": 0.0,
            },
        }))
        self.assertEqual(case["optimization"]["material_interpolation"], "RAMP")
        self.assertEqual(case["optimization"]["ramp_parameter"], 0.0)
        for law in ("ramp", "SIMP-RAMP"):
            with self.subTest(law=law):
                path = self.write_case({
                    "name": "invalid-material-law",
                    "optimization": {"material_interpolation": law},
                })
                with self.assertRaisesRegex(CaseConfigError, "material_interpolation"):
                    load_case(path)
        for parameter in (-0.1, float("nan")):
            with self.subTest(parameter=parameter):
                path = self.write_case({
                    "name": "invalid-ramp-parameter",
                    "optimization": {"ramp_parameter": parameter},
                })
                with self.assertRaisesRegex(CaseConfigError, "ramp_parameter"):
                    load_case(path)

    def test_accepts_ramp_parameter_continuation(self):
        case = load_case(self.write_case({
            "name": "ramp-continuation",
            "optimization": {
                "material_interpolation": "RAMP",
                "ramp_parameter": 1.0,
                "ramp_parameter_final": 3.0,
                "ramp_parameter_continuation_iterations": 4,
            },
        }))
        self.assertEqual(case["optimization"]["ramp_parameter_final"], 3.0)
        self.assertEqual(
            case["optimization"]["ramp_parameter_continuation_iterations"], 4
        )

    def test_rejects_inconsistent_ramp_continuation(self):
        for updates in (
            {"ramp_parameter": 1.0, "ramp_parameter_final": 3.0},
            {"ramp_parameter": 1.0, "ramp_parameter_continuation_iterations": -1},
            {"ramp_parameter": 1.0, "ramp_parameter_final": -0.1,
             "ramp_parameter_continuation_iterations": 4},
        ):
            with self.subTest(updates=updates):
                path = self.write_case({
                    "name": "invalid-ramp-continuation",
                    "optimization": updates,
                })
                with self.assertRaisesRegex(CaseConfigError, "ramp_parameter"):
                    load_case(path)

    def test_rejects_unsupported_formulation(self):
        path = self.write_case({"name": "thermal", "formulation": "unknown"})
        with self.assertRaisesRegex(CaseConfigError, "formulation"):
            load_case(path)

    def test_rejects_sand_before_a_run_when_optimizer_is_nand_only(self):
        case = json.loads((ROOT / "cases/minimal.json").read_text())
        case["formulation"] = "SAND"
        with self.assertRaisesRegex(
                CaseConfigError, "does not support formulation=SAND"):
            load_case(self.write_case(case))

    def test_accepts_bounded_sand_sqp_heat_case(self):
        case = {
            "name": "sand-sqp-heat-small",
            "physics": "heat",
            "benchmark": "volume_to_sink",
            "formulation": "SAND",
            "dimension": 2,
            "optimizer": "SAND_SQP",
            "backend": "serial",
            "discretization": {"polynomial_degree": 1},
            "mesh": {"nx": 8, "ny": 4},
            "optimization": {
                "design_filter": "identity",
                "filter_radius": 0.0,
                "material_interpolation": "SIMP",
                "regularization_type": "none",
            },
        }
        resolved = load_case(self.write_case(case))
        self.assertEqual(resolved["optimizer"], "SAND_SQP")
        self.assertEqual(resolved["response"]["type"], "thermal_compliance")
        self.assertEqual(resolved["mesh"]["effective_subdivisions"], [8, 4])
        case["constraints"] = [{
            "type": "mean_temperature",
            "upper_bound": 10.0,
            "scale": 10.0,
            "region": {
                "name": "hot-half",
                "x_min": 0.5, "x_max": 1.0,
                "y_min": 0.0, "y_max": 1.0,
            },
        }]
        resolved = load_case(self.write_case(case))
        self.assertEqual(len(resolved["constraints"]), 1)
        self.assertEqual(resolved["constraints"][0]["type"], "mean_temperature")

    def test_accepts_elasticity_sand_ks_stress_constraint(self):
        case = json.loads(
            (ROOT / "cases/sand-sqp-elasticity-2d-8x4.json").read_text()
        )
        case["constraints"] = [{
            "type": "ks_maximum_von_mises_stress",
            "upper_bound": 1.75,
            "scale": 1.75,
            "ks_parameter": 12.0,
        }]
        resolved = load_case(self.write_case(case))
        self.assertEqual(resolved["optimizer"], "SAND_SQP")
        self.assertEqual(resolved["formulation"], "SAND")
        self.assertEqual(len(resolved["constraints"]), 1)
        self.assertEqual(
            resolved["constraints"][0]["type"],
            "ks_maximum_von_mises_stress",
        )
        capabilities = optimizer_capabilities(resolved["optimizer"])
        self.assertIn(
            "ks_maximum_von_mises_stress",
            capabilities["constraint_kinds"],
        )

    def test_elasticity_sand_scale_preflight_allows_32x16_tier(self):
        case = json.loads(
            (ROOT / "cases/sand-sqp-elasticity-2d-8x4.json").read_text()
        )
        case["mesh"].update({"nx": 16, "ny": 8})
        resolved = load_case(self.write_case(case))
        self.assertEqual(resolved["mesh"]["effective_subdivisions"], [16, 8])
        capabilities = optimizer_capabilities("SAND_SQP")
        self.assertEqual(capabilities["maximum_design_cells_by_physics"]["elasticity"], 512)
        self.assertEqual(capabilities["maximum_state_dofs_by_physics"]["elasticity"], 1122)
        self.assertEqual(
            capabilities["maximum_optimizer_system_dimension_by_physics"]["elasticity"],
            5000,
        )

        case["mesh"].update({"nx": 32, "ny": 16})
        refined = load_case(self.write_case(case))
        self.assertEqual(refined["mesh"]["effective_subdivisions"], [32, 16])

        case["mesh"].update({"nx": 34, "ny": 16})
        with self.assertRaisesRegex(CaseConfigError, "limited to 512 design cells"):
            load_case(self.write_case(case))

        case["mesh"].update({"nx": 2, "ny": 187})
        with self.assertRaisesRegex(CaseConfigError, "limited to 1122 state DoFs"):
            load_case(self.write_case(case))

        multi_two_load = json.loads(
            (ROOT / "cases/sand-sqp-elasticity-two-load-2d-8x4.json").read_text()
        )
        multi_two_load["mesh"].update({"nx": 32, "ny": 16})
        self.assertEqual(
            load_case(self.write_case(multi_two_load))["mesh"]["effective_subdivisions"],
            [32, 16],
        )

        multi = json.loads(
            (ROOT / "cases/sand-sqp-elasticity-two-load-2d-8x4.json").read_text()
        )
        multi["mesh"].update({"nx": 16, "ny": 8})
        for load in multi["load"]["cases"]:
            load["weight"] = 1.0 / 3.0
        multi["load"]["cases"].append({
            "name": "third-start-check",
            "weight": 1.0 / 3.0,
            "vertical_traction": -1.0,
            "patch": {"center_y": 0.5, "width_y": 0.24},
        })
        self.assertEqual(load_case(self.write_case(multi))["mesh"]["effective_subdivisions"], [16, 8])

    def test_rejects_sand_sqp_unsupported_cases_before_mesh_use(self):
        base = {
            "name": "sand-sqp-preflight",
            "physics": "heat",
            "benchmark": "volume_to_sink",
            "formulation": "SAND",
            "dimension": 2,
            "optimizer": "SAND_SQP",
            "backend": "serial",
            "mesh": {"nx": 8, "ny": 4},
            "optimization": {
                "design_filter": "identity",
                "filter_radius": 0.0,
            },
        }
        rejected = (
            ({"benchmark": "uniform_square_center_sink"},
             "2D Q1 heat volume_to_sink SAND"),
            ({"dimension": 3}, "2D Q1 heat volume_to_sink SAND"),
            ({"backend": "cuda"}, "2D Q1 heat volume_to_sink SAND"),
            ({"discretization": {"polynomial_degree": 2}},
             "2D Q1 heat volume_to_sink SAND"),
            ({"response": {"type": "mean_temperature"}},
             "thermal_compliance objective"),
            ({"constraints": [
                {"type": "mean_temperature"},
                {"type": "mean_temperature"},
            ]}, "at most one mean_temperature"),
            ({"load": {"source_regions": [{"name": "extra"}]}},
             "default single heat source"),
            ({"load": {"sampled_source": "source.csv"}},
             "default single heat source"),
            ({"load": {"cases": [
                {"name": "case-a", "weight": 0.5, "heat_source": 1.0,
                 "source_regions": []},
                {"name": "case-b", "weight": 0.5, "heat_source": 1.0,
                 "source_regions": []},
            ]}},
             "default single heat source"),
            ({"optimization": {"design_filter": "two_field_density"}},
             "supports identity mapping, or two_field_density for elasticity"),
            ({"optimization": {"material_interpolation": "RAMP"}},
             "supports SIMP only"),
            ({"optimization": {"regularization_type": "gradient",
                                "regularization_weight": 0.2}},
             "does not support regularization"),
            ({"mesh": {"nx": 16, "ny": 9}},
             "limited to 128 design cells"),
        )
        for updates, message in rejected:
            with self.subTest(updates=updates):
                case = json.loads(json.dumps(base))
                for key, value in updates.items():
                    if key in {"mesh", "optimization", "load", "response"}:
                        case.setdefault(key, {}).update(value)
                    else:
                        case[key] = value
                with self.assertRaisesRegex(CaseConfigError, message):
                    load_case(self.write_case(case))

    def test_rejects_boolean_dimension_and_unknown_fields(self):
        path = self.write_case({"name": "bad", "dimension": True})
        with self.assertRaisesRegex(CaseConfigError, "dimension"):
            load_case(path)
        path = self.write_case({"name": "bad", "typo": 3})
        with self.assertRaisesRegex(CaseConfigError, "unknown field.*typo"):
            load_case(path)

    def test_rejects_solver_incompatible_with_cg(self):
        path = self.write_case({"name": "bad", "linear_solver": "CG", "operator": "nonsymmetric"})
        with self.assertRaisesRegex(CaseConfigError, "CG requires a symmetric"):
            load_case(path)

    def test_accepts_supported_iterative_solvers_and_solver_options(self):
        for solver in ("CG", "CGJacobi", "CGSSOR"):
            path = self.write_case(
                {
                    "name": "iterative",
                    "linear_solver": solver,
                    "solver_options": {
                        "relative_tolerance": 1e-9,
                        "maximum_iterations": 250,
                    },
                }
            )
            case = load_case(path)
            self.assertEqual(case["linear_solver"], solver)
            self.assertEqual(case["solver_options"]["relative_tolerance"], 1e-9)
            self.assertEqual(case["solver_options"]["maximum_iterations"], 250)

    def test_accepts_matrix_free_heat_with_cg_jacobi(self):
        case = load_case(
            self.write_case(
                {
                    "name": "matrix-free-heat",
                    "physics": "heat",
                    "linear_solver": "CGJacobi",
                    "operator_representation": "matrix_free",
                    "mesh": {"width": 1.0, "height": 1.0},
                }
            )
        )
        self.assertEqual(case["operator_representation"], "matrix_free")

    def test_portable_operator_contract(self):
        base = {
            "name": "portable-heat",
            "physics": "heat",
            "linear_solver": "CGJacobi",
            "operator_representation": "matrix_free_portable",
            "mesh": {"type": "generated_rectangle", "nx": 4, "ny": 4,
                     "width": 1.0, "height": 1.0},
        }
        self.assertEqual(load_case(self.write_case(base))["operator_representation"],
                         "matrix_free_portable")
        elastic = load_case(self.write_case({**base, "physics": "elasticity"}))
        self.assertEqual(elastic["operator_representation"], "matrix_free_portable")
        for overrides in (
                {"linear_solver": "SparseDirect"},
                {"discretization": {"polynomial_degree": 2}},
                {"preconditioner": "geometric_multigrid"},
                {"physics": "elasticity",
                 "discretization": {"kinematics": "plane_stress"}}):
            with self.subTest(overrides=overrides), self.assertRaises(CaseConfigError):
                load_case(self.write_case({**base, **overrides}))

    def test_accepts_unpreconditioned_cg_for_matrix_free_heat(self):
        case = load_case(self.write_case({
            "name": "matrix-free-heat-cg",
            "physics": "heat",
            "linear_solver": "CG",
            "operator_representation": "matrix_free",
            "mesh": {"width": 1.0, "height": 1.0},
        }))
        self.assertEqual(case["linear_solver"], "CG")

    def test_accepts_explicit_geometric_mg_heat_preconditioner(self):
        case = load_case(self.write_case({
            "name": "matrix-free-heat-geometric-mg",
            "physics": "heat",
            "linear_solver": "CG",
            "operator_representation": "matrix_free",
            "preconditioner": "geometric_multigrid",
            "mesh": {"type": "generated_rectangle", "nx": 16, "ny": 8,
                     "width": 2.0, "height": 1.0},
        }))
        self.assertEqual(case["linear_solver"], "CG")
        self.assertEqual(case["preconditioner"], "geometric_multigrid")

    def test_rejects_geometric_mg_heat_without_hierarchy_contract(self):
        base = {
            "name": "invalid-heat-geometric-mg",
            "physics": "heat",
            "linear_solver": "CG",
            "operator_representation": "matrix_free",
            "preconditioner": "geometric_multigrid",
            "mesh": {"type": "generated_rectangle", "nx": 16, "ny": 8,
                     "width": 2.0, "height": 1.0},
        }
        for overrides in (
            {"mesh": {"type": "generated_rectangle", "nx": 12, "ny": 8,
                       "width": 2.0, "height": 1.0}},
            {"discretization": {"polynomial_degree": 2}},
            {"operator_representation": "assembled"},
            {"physics": "elasticity"},
        ):
            case_data = {**base, **overrides}
            with self.subTest(overrides=overrides):
                with self.assertRaisesRegex(CaseConfigError, "preconditioner|geometric_multigrid"):
                    load_case(self.write_case(case_data))

    def test_accepts_2d_elasticity_matrix_free_cantilever(self):
        case = load_case(self.write_case({
            "name": "matrix-free-elasticity-2d",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "dimension": 2,
            "linear_solver": "CGJacobi",
            "operator_representation": "matrix_free",
            "mesh": {"type": "generated_rectangle", "nx": 4, "ny": 2,
                     "width": 2.0, "height": 1.0},
        }))
        self.assertEqual(case["operator_representation"], "matrix_free")

    def test_accepts_native_cpu_matrix_free_2d_elasticity(self):
        case = load_case(self.write_case({
            "name": "native-matrix-free-elasticity-2d",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "dimension": 2,
            "backend": "serial",
            "linear_solver": "CGJacobi",
            "operator_representation": "matrix_free_cpu",
            "mesh": {"type": "generated_rectangle", "nx": 4, "ny": 2,
                     "width": 2.0, "height": 1.0},
        }))
        self.assertEqual(case["operator_representation"], "matrix_free_cpu")

    def test_accepts_unpreconditioned_cg_for_native_cpu_matrix_free_elasticity(self):
        case = load_case(self.write_case({
            "name": "native-matrix-free-elasticity-cg",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "dimension": 2,
            "backend": "serial",
            "linear_solver": "CG",
            "operator_representation": "matrix_free_cpu",
            "mesh": {"type": "generated_rectangle", "nx": 4, "ny": 2,
                     "width": 2.0, "height": 1.0},
        }))
        self.assertEqual(case["linear_solver"], "CG")

    def test_accepts_native_cpu_matrix_free_mg_hierarchy(self):
        case = load_case(self.write_case({
            "name": "native-matrix-free-elasticity-mg",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "dimension": 2,
            "backend": "serial",
            "linear_solver": "CGMG",
            "operator_representation": "matrix_free_cpu",
            "mesh": {"type": "generated_rectangle", "nx": 8, "ny": 4,
                     "width": 2.0, "height": 1.0},
        }))
        self.assertEqual(case["linear_solver"], "CGMG")
        self.assertEqual(case["operator_representation"], "matrix_free_cpu")

    def test_native_cpu_matrix_free_jacobi_keeps_general_mesh_sizes(self):
        case = load_case(self.write_case({
            "name": "native-matrix-free-elasticity-jacobi-general-grid",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "dimension": 2,
            "backend": "serial",
            "linear_solver": "CGJacobi",
            "operator_representation": "matrix_free_cpu",
            "mesh": {"type": "generated_rectangle", "nx": 6, "ny": 3,
                     "width": 2.0, "height": 1.0},
        }))
        self.assertEqual(case["linear_solver"], "CGJacobi")

    def test_rejects_cgmg_without_native_refinement_hierarchy(self):
        base = {
            "name": "invalid-matrix-free-mg",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "dimension": 2,
            "backend": "serial",
            "linear_solver": "CGMG",
            "operator_representation": "matrix_free_cpu",
            "mesh": {"type": "generated_rectangle", "nx": 8, "ny": 4,
                     "width": 2.0, "height": 1.0},
        }
        for overrides in (
            {"operator_representation": "assembled"},
            {"operator_representation": "matrix_free"},
            {"mesh": {"type": "generated_rectangle", "nx": 6, "ny": 3,
                      "width": 2.0, "height": 1.0}},
            {"mesh": {"type": "generated_rectangle", "nx": 10, "ny": 4,
                      "width": 2.0, "height": 1.0}},
        ):
            data = {**base, **overrides}
            with self.subTest(overrides=overrides):
                with self.assertRaisesRegex(CaseConfigError, "CGMG"):
                    load_case(self.write_case(data))

    def test_native_cpu_matrix_free_3d_mg_hierarchy(self):
        base = {
            "name": "native-matrix-free-elasticity-3d-mg",
            "physics": "elasticity", "benchmark": "cantilever", "dimension": 3,
            "backend": "serial", "linear_solver": "CGMG",
            "operator_representation": "matrix_free_cpu",
            "mesh": {"type": "generated_box", "nx": 8, "ny": 4, "nz": 4,
                     "width": 2.0, "height": 1.0, "depth": 1.0},
        }
        self.assertEqual(load_case(self.write_case(base))["linear_solver"], "CGMG")
        for mesh in ({"nx": 8, "ny": 4, "nz": 2}, {"nx": 6, "ny": 3, "nz": 3}):
            data = {**base, "mesh": {**base["mesh"], **mesh}}
            with self.subTest(mesh=mesh):
                with self.assertRaisesRegex(CaseConfigError, "CGMG"):
                    load_case(self.write_case(data))

    def test_rejects_native_cpu_matrix_free_outside_supported_path(self):
        base = {
            "name": "unsupported-native-matrix-free",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "dimension": 2,
            "backend": "serial",
            "linear_solver": "CGJacobi",
            "operator_representation": "matrix_free_cpu",
            "mesh": {"type": "generated_rectangle", "nx": 4, "ny": 2,
                     "width": 2.0, "height": 1.0},
        }
        for overrides in (
            {"physics": "heat", "benchmark": "volume_to_sink"},
            {"backend": "cuda"},
            {"linear_solver": "SparseDirectUMFPACK"},
        ):
            data = {**base, **overrides}
            with self.subTest(overrides=overrides):
                with self.assertRaisesRegex(CaseConfigError, "matrix_free_cpu"):
                    load_case(self.write_case(data))

    def test_rejects_matrix_free_for_unsupported_solver_or_physics(self):
        cases = [
            {"linear_solver": "SparseDirectUMFPACK"},
            {"linear_solver": "CGSSOR"},
        ]
        for overrides in cases:
            data = {
                "name": "unsupported-matrix-free",
                "physics": "heat",
                "linear_solver": "CGJacobi",
                "operator_representation": "matrix_free",
                "mesh": {"width": 1.0, "height": 1.0},
            }
            data.update(overrides)
            with self.subTest(overrides=overrides):
                with self.assertRaisesRegex(CaseConfigError, "matrix_free"):
                    load_case(self.write_case(data))

    def test_rejects_invalid_mvp_parameters(self):
        path = self.write_case({"name": "bad", "mesh": {"nx": 0}})
        with self.assertRaisesRegex(CaseConfigError, "mesh.nx"):
            load_case(path)
        path = self.write_case(
            {"name": "bad", "optimization": {"volume_fraction": 1.2}}
        )
        with self.assertRaisesRegex(CaseConfigError, "volume_fraction"):
            load_case(path)
        path = self.write_case(
            {
                "name": "bad",
                "optimization": {"volume_fraction": 0.4, "minimum_density": 0.4},
            }
        )
        with self.assertRaisesRegex(CaseConfigError, "minimum_density"):
            load_case(path)

    def test_resolves_uniform_h_refinement_and_enforces_mesh_budget(self):
        refined = load_case(self.write_case({
            "name": "uniform-h-level-one",
            "linear_solver": "CGJacobi",
            "mesh": {"nx": 8, "ny": 4, "refinement_level": 2},
        }))
        self.assertEqual(refined["mesh"]["nx"], 8)
        self.assertEqual(refined["mesh"]["refinement_level"], 2)
        self.assertEqual(refined["mesh"]["effective_subdivisions"], [32, 16])

        refined_3d = load_case(self.write_case({
            "name": "uniform-h-level-one-3d",
            "physics": "heat",
            "dimension": 3,
            "mesh": {"type": "generated_box", "nx": 4, "ny": 3,
                     "nz": 2, "refinement_level": 1,
                     "width": 1.0, "height": 1.0, "depth": 1.0},
        }))
        self.assertEqual(refined_3d["mesh"]["effective_subdivisions"],
                         [8, 6, 4])

        with self.assertRaisesRegex(CaseConfigError, "refinement_level"):
            load_case(self.write_case({
                "name": "invalid-h-level", "mesh": {"refinement_level": 7},
            }))
        with self.assertRaisesRegex(CaseConfigError, "preflight limit"):
            load_case(self.write_case({
                "name": "excessive-h-refinement",
                "linear_solver": "CGJacobi",
                "mesh": {"nx": 64, "ny": 32, "refinement_level": 4},
            }))

    def test_cli_run_forwards_resolved_case_to_executable(self):
        case_path = self.write_case(
            {
                "name": "cli.heat",
                "optimization": {"iterations": 4, "volume_fraction": 0.35,
                                 "design_filter": "one_field_sensitivity"},
                "backend": "cuda",
                "physics": "heat",
                "mesh": {"nx": 6, "ny": 3, "refinement_level": 2,
                         "origin": [-2.0, 3.5],
                         "width": 1.0, "height": 1.0},
                "response": {"type": "thermal_compliance"},
                "linear_solver": "CGJacobi",
                "operator_representation": "matrix_free",
                "outputs": {"density_field": "none"},
                "solver_options": {
                    "relative_tolerance": 1e-9,
                    "maximum_iterations": 250,
                },
            }
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            fake_executable = temp / "fake_solver.py"
            fake_executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            fake_executable.chmod(0o755)
            output_directory = temp / "run-output"
            environment = {**os.environ, "CAPTURE_ARGS": str(capture_path)}
            result = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "topd2.py"),
                    "run",
                    str(case_path),
                    "--executable",
                    str(fake_executable),
                    "--output-dir",
                    str(output_directory),
                ],
                capture_output=True,
                text=True,
                env=environment,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(output_directory.is_dir())
            resolved_path = output_directory / "cli.heat.resolved.json"
            self.assertTrue(resolved_path.is_file())
            resolved_case = json.loads(resolved_path.read_text(encoding="utf-8"))
            self.assertEqual(resolved_case["backend"], "cuda")
            self.assertEqual(resolved_case["outputs"]["density_field"], "none")
            self.assertEqual(resolved_case["mesh"]["nx"], 6)
            self.assertEqual(resolved_case["mesh"]["effective_subdivisions"],
                             [24, 12])
            self.assertEqual(resolved_case["mesh"]["origin"], [-2.0, 3.5])
            self.assertEqual(resolved_case["operator_representation"], "matrix_free")
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            self.assertEqual(resolved["--nx"], "24")
            self.assertEqual(resolved["--operator-representation"], "matrix_free")
            self.assertEqual(resolved["--ny"], "12")
            self.assertEqual(resolved["--iterations"], "4")
            self.assertEqual(resolved["--volume-fraction"], "0.35")
            self.assertEqual(resolved["--design-filter"],
                             "one_field_sensitivity")
            self.assertEqual(resolved["--backend"], "cuda")
            self.assertEqual(resolved["--linear-solver"], "CGJacobi")
            self.assertEqual(resolved["--solver-tolerance"], "1e-09")
            self.assertEqual(resolved["--solver-max-iterations"], "250")
            self.assertEqual(resolved["--density-output"], "none")
            self.assertEqual(resolved["--origin-x"], "-2.0")
            self.assertEqual(resolved["--origin-y"], "3.5")
            self.assertEqual(
                resolved["--output-prefix"],
                str(output_directory / "cli.heat"),
            )

    def test_cli_run_forwards_3d_box_inputs(self):
        case_path = self.write_case(
            {
                "name": "cube.run",
                "physics": "heat",
                "dimension": 3,
                "mesh": {
                    "type": "generated_box",
                    "nx": 3,
                    "ny": 2,
                    "nz": 4,
                    "width": 1.0,
                    "height": 1.0,
                    "depth": 1.0,
                },
                "response": {"type": "thermal_compliance"},
            }
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            fake_executable = temp / "fake_solver.py"
            fake_executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            fake_executable.chmod(0o755)
            environment = {**os.environ, "CAPTURE_ARGS": str(capture_path)}
            result = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "topd2.py"),
                    "run",
                    str(case_path),
                    "--executable",
                    str(fake_executable),
                    "--output-dir",
                    str(temp / "output"),
                ],
                capture_output=True,
                text=True,
                env=environment,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            self.assertEqual(resolved["--dimension"], "3")
            self.assertEqual(resolved["--nz"], "4")
            self.assertEqual(resolved["--depth"], "1.0")

    def test_cli_forwards_3d_cantilever_load_patch(self):
        case_path = self.write_case({
            "name": "localized-3d-load",
            "physics": "elasticity",
            "dimension": 3,
            "benchmark": "cantilever",
            "mesh": {"type": "generated_box", "nx": 8, "ny": 8, "nz": 8,
                     "width": 2.0, "height": 1.0, "depth": 1.0},
            "load": {"vertical_traction": -2.0,
                     "patch": {"center_y": 0.45, "center_z": 0.55,
                               "width_y": 0.25, "width_z": 0.3}},
        })
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            fake_executable = temp / "fake_solver.py"
            fake_executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            fake_executable.chmod(0o755)
            environment = {**os.environ, "CAPTURE_ARGS": str(capture_path)}
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools" / "topd2.py"), "run",
                 str(case_path), "--executable", str(fake_executable),
                 "--output-dir", str(temp / "output")],
                capture_output=True, text=True, env=environment,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            self.assertEqual(resolved["--load-patch-y-center"], "0.45")
            self.assertEqual(resolved["--load-patch-z-center"], "0.55")
            self.assertEqual(resolved["--load-patch-y-width"], "0.25")
            self.assertEqual(resolved["--load-patch-z-width"], "0.3")

    def test_cli_forwards_2d_cantilever_load_patch(self):
        case_path = self.write_case({
            "name": "localized-2d-load",
            "physics": "elasticity",
            "dimension": 2,
            "benchmark": "cantilever",
            "mesh": {"type": "generated_rectangle", "nx": 8, "ny": 8,
                     "width": 2.0, "height": 1.0},
            "load": {"vertical_traction": -2.0,
                     "patch": {"center_y": 0.5, "width_y": 0.2}},
        })
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            fake_executable = temp / "fake_solver.py"
            fake_executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            fake_executable.chmod(0o755)
            environment = {**os.environ, "CAPTURE_ARGS": str(capture_path)}
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools" / "topd2.py"), "run",
                 str(case_path), "--executable", str(fake_executable),
                 "--output-dir", str(temp / "output")],
                capture_output=True, text=True, env=environment,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            self.assertEqual(resolved["--load-patch-y-center"], "0.5")
            self.assertEqual(resolved["--load-patch-y-width"], "0.2")
            self.assertNotIn("--load-patch-z-center", resolved)

    def test_cli_prints_resolved_configuration(self):
        path = self.write_case({"name": "cantilever"})
        result = subprocess.run(
            [sys.executable, str(ROOT / "tools" / "topd2.py"), "validate", str(path)],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["physics"], "elasticity")

    def test_cli_run_forwards_heat_case_to_executable(self):
        case_path = self.write_case(
            {
                "name": "heat-sink",
                "physics": "heat",
                "mesh": {"nx": 6, "ny": 3, "width": 1.0, "height": 1.0},
                "material": {"thermal_conductivity": 2.5},
                "load": {"heat_source": 3.0},
                "response": {
                    "type": "mean_temperature",
                    "region": {
                        "name": "hot-side",
                        "x_min": 0.5,
                        "x_max": 1.0,
                        "y_min": 0.0,
                        "y_max": 1.0,
                    },
                },
            }
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            fake_executable = temp / "fake_solver.py"
            fake_executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            fake_executable.chmod(0o755)
            environment = {**os.environ, "CAPTURE_ARGS": str(capture_path)}
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools" / "topd2.py"), "run",
                 str(case_path), "--executable", str(fake_executable),
                 "--output-dir", str(temp / "case-output")],
                capture_output=True, text=True, env=environment,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            self.assertEqual(resolved["--physics"], "heat")
            self.assertEqual(resolved["--thermal-conductivity"], "2.5")
            self.assertEqual(resolved["--heat-source"], "3.0")
            self.assertEqual(resolved["--response-type"], "mean_temperature")
            self.assertEqual(resolved["--response-region-name"], "hot-side")
            self.assertEqual(resolved["--response-x-min"], "0.5")

    def test_cli_run_forwards_heat_constraints_to_executable(self):
        constraint = {
            "type": "mean_temperature",
            "upper_bound": 1.2,
            "scale": 0.6,
            "region": {
                "name": "hot", "x_min": 0.2, "x_max": 0.8,
                "y_min": 0.2, "y_max": 0.8,
            },
        }
        case_path = self.write_case({
            "name": "heat-temperature-cap",
            "physics": "heat",
            "optimizer": "MMA",
            "mesh": {"width": 1.0, "height": 1.0},
            "response": {"type": "thermal_compliance"},
            "constraints": [constraint],
        })
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            fake_executable = temp / "fake_solver.py"
            fake_executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            fake_executable.chmod(0o755)
            environment = {**os.environ, "CAPTURE_ARGS": str(capture_path)}
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools" / "topd2.py"), "run",
                 str(case_path), "--executable", str(fake_executable),
                 "--output-dir", str(temp / "output")],
                capture_output=True, text=True, env=environment,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            self.assertEqual(
                json.loads(resolved["--heat-constraints-json"]), [constraint]
            )

    def test_cli_run_forwards_heat_ks_parameter_to_executable(self):
        constraint = {
            "type": "ks_maximum_temperature", "upper_bound": 10.0,
            "scale": 10.0, "ks_parameter": 2.5,
            "region": {"name": "hot", "x_min": 0.2, "x_max": 0.8,
                       "y_min": 0.2, "y_max": 0.8},
        }
        case_path = self.write_case({
            "name": "heat-ks-temperature-cap", "physics": "heat",
            "optimizer": "MMA", "mesh": {"width": 1.0, "height": 1.0},
            "response": {"type": "thermal_compliance"},
            "constraints": [constraint],
        })
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            fake_executable = temp / "fake_solver.py"
            fake_executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            fake_executable.chmod(0o755)
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools" / "topd2.py"), "run",
                 str(case_path), "--executable", str(fake_executable),
                 "--output-dir", str(temp / "output")],
                capture_output=True, text=True,
                env={**os.environ, "CAPTURE_ARGS": str(capture_path)},
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            forwarded = json.loads(resolved["--heat-constraints-json"])
            self.assertEqual(forwarded, [constraint])

    def test_accepts_finite_centered_square_heat_sink(self):
        case = load_case(self.write_case({
            "name": "uniform-square-sink",
            "physics": "heat",
            "benchmark": "uniform_square_center_sink",
            "mesh": {"nx": 80, "ny": 80, "width": 1.0, "height": 1.0},
            "load": {"heat_source": 1.0,
                     "sink": {"center_y": 0.5, "width_y": 0.05}},
            "response": {"type": "thermal_compliance"},
        }))
        self.assertEqual(case["load"]["sink"],
                         {"center_y": 0.5, "width_y": 0.05})

    def test_rejects_invalid_finite_centered_heat_sink(self):
        for sink, dimension in (
            ({"center_y": 0.5, "width_y": 0.0}, 2),
            ({"center_y": 0.5, "width_y": 1.1}, 2),
            ({"center_y": 0.98, "width_y": 0.1}, 2),
            ({"center_y": float("nan"), "width_y": 0.1}, 2),
            ({"center_y": 0.5, "width_y": 0.1}, 3),
        ):
            with self.subTest(sink=sink, dimension=dimension):
                data = {
                    "name": "bad-square-sink",
                    "physics": "heat",
                    "benchmark": "uniform_square_center_sink",
                    "dimension": dimension,
                    "mesh": {"type": "generated_box" if dimension == 3 else
                             "generated_rectangle", "nx": 8, "ny": 8,
                             "width": 1.0, "height": 1.0,
                             **({"nz": 8, "depth": 1.0} if dimension == 3 else {})},
                    "load": {"sink": sink},
                }
                with self.assertRaisesRegex(CaseConfigError, "sink|2D"):
                    load_case(self.write_case(data))

    def test_cli_forwards_centered_heat_sink(self):
        case_path = self.write_case({
            "name": "uniform-square-sink",
            "physics": "heat",
            "benchmark": "uniform_square_center_sink",
            "mesh": {"nx": 80, "ny": 80, "width": 1.0, "height": 1.0},
            "load": {"sink": {"center_y": 0.4, "width_y": 0.05}},
            "response": {"type": "thermal_compliance"},
        })
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            executable = temp / "fake_solver.py"
            executable.write_text(
                "#!/usr/bin/env python3\nimport json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            executable.chmod(0o755)
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools" / "topd2.py"), "run",
                 str(case_path), "--executable", str(executable),
                 "--output-dir", str(temp / "output")],
                capture_output=True, text=True,
                env={**os.environ, "CAPTURE_ARGS": str(capture_path)},
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            self.assertEqual(resolved["--benchmark"],
                             "uniform_square_center_sink")
            self.assertEqual(resolved["--heat-sink-y-center"], "0.4")
            self.assertEqual(resolved["--heat-sink-y-width"], "0.05")

    def test_cli_run_forwards_3d_heat_mean_temperature_region(self):
        case_path = self.write_case({
            "name": "heat-cube-mean",
            "physics": "heat",
            "dimension": 3,
            "mesh": {"type": "generated_box", "nx": 2, "ny": 2, "nz": 2,
                     "width": 1.0, "height": 1.0, "depth": 1.0},
            "response": {
                "type": "mean_temperature",
                "region": {"name": "hot-core", "x_min": 0.25,
                           "x_max": 0.75, "y_min": 0.0, "y_max": 1.0,
                           "z_min": 0.2, "z_max": 0.8},
            },
        })
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            fake_executable = temp / "fake_solver.py"
            fake_executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            fake_executable.chmod(0o755)
            environment = {**os.environ, "CAPTURE_ARGS": str(capture_path)}
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools" / "topd2.py"), "run",
                 str(case_path), "--executable", str(fake_executable),
                 "--output-dir", str(temp / "case-output")],
                capture_output=True, text=True, env=environment,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            self.assertEqual(resolved["--response-type"], "mean_temperature")
            self.assertEqual(resolved["--response-region-name"], "hot-core")
            self.assertEqual(resolved["--response-z-min"], "0.2")
            self.assertEqual(resolved["--response-z-max"], "0.8")

    def test_cli_run_forwards_mbb_benchmark(self):
        case_path = self.write_case(
            {
                "name": "mbb-reference",
                "physics": "elasticity",
                "benchmark": "mbb_half",
                "mesh": {"nx": 60, "ny": 20, "width": 3.0, "height": 1.0},
                "load": {"point_force": -1.0},
                "optimization": {
                    "volume_fraction": 0.5,
                    "iterations": 500,
                    "filter_radius": 0.075,
                    "move_limit": 0.2,
                    "penalty": 4.5,
                    "penalty_final": 5.0,
                    "penalty_continuation_iterations": 20,
                    "material_interpolation": "RAMP",
                    "ramp_parameter": 2.5,
                    "ramp_parameter_final": 4.0,
                    "ramp_parameter_continuation_iterations": 12,
                    "minimum_density": 0.0,
                    "minimum_stiffness_ratio": 1e-9,
                    "change_tolerance": 0.01,
                },
            }
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            capture_path = temp / "args.json"
            fake_executable = temp / "fake_solver.py"
            fake_executable.write_text(
                "#!/usr/bin/env python3\n"
                "import json, os, sys\n"
                "from pathlib import Path\n"
                "Path(os.environ['CAPTURE_ARGS']).write_text(json.dumps(sys.argv[1:]))\n",
                encoding="utf-8",
            )
            fake_executable.chmod(0o755)
            environment = {**os.environ, "CAPTURE_ARGS": str(capture_path)}
            result = subprocess.run(
                [sys.executable, str(ROOT / "tools" / "topd2.py"), "run",
                 str(case_path), "--executable", str(fake_executable),
                 "--output-dir", str(temp / "case-output")],
                capture_output=True, text=True, env=environment,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = json.loads(capture_path.read_text(encoding="utf-8"))
            resolved = dict(zip(arguments[::2], arguments[1::2]))
            self.assertEqual(resolved["--benchmark"], "mbb_half")
            self.assertEqual(resolved["--width"], "3.0")
            self.assertEqual(resolved["--point-force"], "-1.0")
            self.assertEqual(resolved["--iterations"], "500")
            self.assertEqual(resolved["--filter-radius"], "0.075")
            self.assertEqual(resolved["--penalty"], "4.5")
            self.assertEqual(resolved["--penalty-final"], "5.0")
            self.assertEqual(resolved["--penalty-continuation-iterations"], "20")
            self.assertEqual(resolved["--material-interpolation"], "RAMP")
            self.assertEqual(resolved["--ramp-parameter"], "2.5")
            self.assertEqual(resolved["--ramp-parameter-final"], "4.0")
            self.assertEqual(resolved["--ramp-parameter-continuation-iterations"], "12")
            self.assertEqual(resolved["--minimum-density"], "0.0")
            self.assertEqual(resolved["--minimum-stiffness-ratio"], "1e-09")
            self.assertEqual(resolved["--change-tolerance"], "0.01")


    def test_domain_regions_default_to_all_design_and_snap_to_cell_faces(self):
        default = load_case(self.write_case({
            "name": "heat-no-domain-regions",
            "physics": "heat",
            "benchmark": "volume_to_sink",
        }))
        self.assertEqual(default["domain_regions"], [])

        data = {
            "name": "heat-domain-regions",
            "physics": "heat",
            "benchmark": "volume_to_sink",
            "mesh": {
                "nx": 4, "ny": 4, "origin": [2.0, -1.0],
                "width": 2.0, "height": 1.0,
            },
            "domain_regions": [
                {
                    "name": "fixed-rim",
                    "role": "nondesign_solid",
                    "bounds": {
                        "x": [3.0000000000001, 4.0000000000001],
                        "y": [-1.0, 0.0],
                    },
                },
                {
                    "name": "void-keepout",
                    "role": "nondesign_void",
                    "bounds": {
                        "x": [2.0, 2.5], "y": [-0.5, 0.0],
                    },
                },
            ],
        }
        resolved = load_case(self.write_case(data))
        self.assertEqual(resolved["domain_regions"], [
            {
                "name": "fixed-rim", "role": "nondesign_solid",
                "bounds": {"x": [3.0, 4.0], "y": [-1.0, 0.0]},
            },
            {
                "name": "void-keepout", "role": "nondesign_void",
                "bounds": {"x": [2.0, 2.5], "y": [-0.5, 0.0]},
            },
        ])

        for optimizer in ("MMA", "GCMMA"):
            with self.subTest(optimizer=optimizer):
                optimizer_case = json.loads(json.dumps(data))
                optimizer_case["optimizer"] = optimizer
                optimizer_case["response"] = {"type": "thermal_compliance"}
                selected = load_case(self.write_case(optimizer_case))
                self.assertEqual(selected["optimizer"], optimizer)

    def test_domain_regions_reject_misaligned_overlapping_and_empty_bounds(self):
        base = {
            "name": "heat-domain-region-invalid",
            "physics": "heat",
            "benchmark": "volume_to_sink",
            "mesh": {"nx": 4, "ny": 4, "width": 1.0, "height": 1.0},
            "domain_regions": [{
                "name": "fixed-rim", "role": "nondesign_solid",
                "bounds": {"x": [0.0, 0.5], "y": [0.0, 1.0]},
            }],
        }
        data = json.loads(json.dumps(base))
        data["domain_regions"][0]["bounds"]["x"][1] = 0.55
        with self.assertRaisesRegex(CaseConfigError, "align with generated mesh"):
            load_case(self.write_case(data))

        data = json.loads(json.dumps(base))
        data["domain_regions"].append({
            "name": "overlap", "role": "nondesign_void",
            "bounds": {"x": [0.25, 0.75], "y": [0.0, 0.5]},
        })
        with self.assertRaisesRegex(CaseConfigError, "overlaps another domain region"):
            load_case(self.write_case(data))

        data = json.loads(json.dumps(base))
        data["domain_regions"][0]["bounds"]["x"] = [0.5, 0.5]
        with self.assertRaisesRegex(CaseConfigError, "selects no mesh cells"):
            load_case(self.write_case(data))

    def test_domain_regions_reject_unsupported_contexts_and_model_features(self):
        base = {
            "name": "heat-domain-region-context",
            "physics": "heat",
            "benchmark": "volume_to_sink",
            "mesh": {"nx": 4, "ny": 4, "width": 1.0, "height": 1.0},
            "domain_regions": [{
                "name": "fixed-rim", "role": "nondesign_solid",
                "bounds": {"x": [0.75, 1.0], "y": [0.0, 1.0]},
            }],
        }
        data = json.loads(json.dumps(base))
        data["physics"] = "elasticity"
        data["benchmark"] = "mbb_half"
        data["mesh"]["width"] = 3.0
        with self.assertRaisesRegex(CaseConfigError, "domain_regions currently require"):
            load_case(self.write_case(data))

        data = json.loads(json.dumps(base))
        data["benchmark"] = "uniform_square_center_sink"
        data["dimension"] = 3
        data["mesh"].update({"type": "generated_box", "nz": 2, "depth": 1.0})
        with self.assertRaisesRegex(
                CaseConfigError, "uniform_square_center_sink is supported in 2D only"):
            load_case(self.write_case(data))

        data = json.loads(json.dumps(base))
        data["optimization"] = {"design_filter": "three_field_projected"}
        with self.assertRaisesRegex(CaseConfigError, "regional smooth projection requires"):
            load_case(self.write_case(data))

        data = json.loads(json.dumps(base))
        data["optimization"] = {
            "regularization_type": "gradient",
            "regularization_weight": 0.1,
            "regularization_length_scale": 0.1,
        }
        with self.assertRaisesRegex(CaseConfigError, "require regularization_type=none"):
            load_case(self.write_case(data))

    def test_elasticity_cantilever_domain_regions_require_supported_setup(self):
        base = {
            "name": "elasticity-cantilever-domain-region",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "formulation": "NAND",
            "dimension": 2,
            "mesh": {
                "type": "generated_rectangle",
                "nx": 8, "ny": 4, "width": 2.0, "height": 1.0,
            },
            "response": {"type": "compliance"},
            "domain_regions": [{
                "name": "fixed-rim", "role": "nondesign_solid",
                "bounds": {"x": [0.0, 0.5], "y": [0.0, 1.0]},
            }],
        }
        resolved = load_case(self.write_case(base))
        self.assertEqual(resolved["domain_regions"], base["domain_regions"])
        self.assertEqual(resolved["response"]["type"], "compliance")

        projected = json.loads(json.dumps(base))
        projected["optimization"] = {"design_filter": "three_field_projected"}
        self.assertEqual(load_case(self.write_case(projected))["optimization"]["design_filter"],
                         "three_field_projected")
        projected["optimizer"] = "GCMMA"
        with self.assertRaisesRegex(CaseConfigError, "GCMMA currently requires"):
            load_case(self.write_case(projected))

        unsupported = json.loads(json.dumps(base))
        unsupported["optimizer"] = "BESO"
        unsupported["optimization"] = {
            "design_filter": "one_field_sensitivity",
            "minimum_density": 0.0,
            "penalty": 1.0,
            "penalty_final": 1.0,
        }
        unsupported["mesh"]["nx"] = 20
        unsupported["mesh"]["ny"] = 10
        with self.assertRaisesRegex(
                CaseConfigError, "elasticity domain_regions currently support"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["optimization"] = {"design_filter": "one_field_sensitivity"}
        with self.assertRaisesRegex(
                CaseConfigError, "require density filtering"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["optimization"] = {
            "regularization_type": "gradient",
            "regularization_weight": 0.1,
            "regularization_length_scale": 0.1,
        }
        with self.assertRaisesRegex(
                CaseConfigError, "require regularization_type=none"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["response"] = {"type": "thermal_compliance"}
        with self.assertRaisesRegex(
                CaseConfigError, "response.type for elasticity must be one of compliance"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["load"] = {"cases": [
            {
                "name": "upper-edge", "weight": 0.5,
                "vertical_traction": -1.0,
                "patch": {"center_y": 0.75, "width_y": 0.2},
            },
            {
                "name": "lower-edge", "weight": 0.5,
                "vertical_traction": -1.0,
                "patch": {"center_y": 0.25, "width_y": 0.2},
            },
        ]}
        with self.assertRaisesRegex(
                CaseConfigError, "currently support one cantilever load case"):
            load_case(self.write_case(unsupported))

    def test_3d_heat_box_domain_regions_require_supported_setup(self):
        base = {
            "name": "heat-3d-domain-region",
            "physics": "heat",
            "benchmark": "volume_to_sink",
            "formulation": "NAND",
            "dimension": 3,
            "optimizer": "OC",
            "mesh": {
                "type": "generated_box",
                "nx": 4, "ny": 3, "nz": 2,
                "width": 1.0, "height": 1.0, "depth": 1.0,
            },
            "domain_regions": [{
                "name": "fixed-cap",
                "role": "nondesign_solid",
                "bounds": {
                    "x": [0.0, 0.25],
                    "y": [0.0, 1.0],
                    "z": [0.5, 1.0],
                },
            }],
        }
        resolved = load_case(self.write_case(base))
        self.assertEqual(
            [(region["name"], region["role"])
             for region in resolved["domain_regions"]],
            [(region["name"], region["role"])
             for region in base["domain_regions"]],
        )
        for actual, expected in zip(
                resolved["domain_regions"], base["domain_regions"]):
            for axis in ("x", "y", "z"):
                for actual_bound, expected_bound in zip(
                        actual["bounds"][axis], expected["bounds"][axis]):
                    self.assertAlmostEqual(actual_bound, expected_bound)
        self.assertEqual(resolved["mesh"]["effective_subdivisions"], [4, 3, 2])

        unsupported = json.loads(json.dumps(base))
        unsupported["optimizer"] = "GCMMA"
        with self.assertRaisesRegex(CaseConfigError, "GCMMA currently supports 2D"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["optimization"] = {"design_filter": "one_field_sensitivity"}
        with self.assertRaisesRegex(
                CaseConfigError, "3D heat domain_regions currently require "
                "design_filter=two_field_density"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["optimization"] = {
            "regularization_type": "gradient",
            "regularization_weight": 0.1,
            "regularization_length_scale": 0.1,
        }
        with self.assertRaisesRegex(
                CaseConfigError, "3D heat domain_regions currently require "
                "regularization_type=none"):
            load_case(self.write_case(unsupported))

        constrained = json.loads(json.dumps(base))
        constrained["optimizer"] = "MMA"
        constrained["constraints"] = [{
            "type": "mean_temperature",
            "upper_bound": 1.25,
            "scale": 1.25,
            "region": {
                "name": "heated-zone",
                "x_min": 0.25, "x_max": 0.75,
                "y_min": 0.25, "y_max": 0.75,
                "z_min": 0.25, "z_max": 0.75,
            },
        }]
        constrained_case = load_case(self.write_case(constrained))
        self.assertEqual(constrained_case["optimizer"], "MMA")
        self.assertEqual(len(constrained_case["constraints"]), 1)

    def test_3d_elasticity_box_domain_regions_require_supported_setup(self):
        base = {
            "name": "elasticity-3d-domain-region",
            "physics": "elasticity",
            "benchmark": "cantilever",
            "formulation": "NAND",
            "dimension": 3,
            "optimizer": "OC",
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
        resolved = load_case(self.write_case(base))
        self.assertEqual(
            [(region["name"], region["role"])
             for region in resolved["domain_regions"]],
            [(region["name"], region["role"])
             for region in base["domain_regions"]],
        )
        for actual, expected in zip(
                resolved["domain_regions"], base["domain_regions"]):
            for axis in ("x", "y", "z"):
                for actual_bound, expected_bound in zip(
                        actual["bounds"][axis], expected["bounds"][axis]):
                    self.assertAlmostEqual(actual_bound, expected_bound)
        self.assertEqual(resolved["mesh"]["effective_subdivisions"], [6, 4, 3])

        unsupported = json.loads(json.dumps(base))
        unsupported["optimizer"] = "GCMMA"
        with self.assertRaisesRegex(CaseConfigError, "GCMMA currently supports 2D"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["optimizer"] = "BESO"
        with self.assertRaisesRegex(CaseConfigError, "2D elasticity cantilevers"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["optimization"] = {"design_filter": "one_field_sensitivity"}
        with self.assertRaisesRegex(
                CaseConfigError,
                "3D elasticity domain_regions currently require "
                "design_filter=two_field_density"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["optimization"] = {"design_filter": "three_field_projected"}
        with self.assertRaisesRegex(
                CaseConfigError,
                "3D elasticity domain_regions currently require "
                "design_filter=two_field_density"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["optimization"] = {
            "regularization_type": "gradient",
            "regularization_weight": 0.1,
            "regularization_length_scale": 0.1,
        }
        with self.assertRaisesRegex(
                CaseConfigError,
                "3D elasticity domain_regions currently require "
                "regularization_type=none"):
            load_case(self.write_case(unsupported))

        unsupported = json.loads(json.dumps(base))
        unsupported["load"]["cases"] = [
            {
                "name": "upper-edge", "weight": 0.5,
                "vertical_traction": -1.0,
                "patch": {
                    "center_y": 0.75, "center_z": 0.75,
                    "width_y": 0.2, "width_z": 0.2,
                },
            },
            {
                "name": "lower-edge", "weight": 0.5,
                "vertical_traction": -1.0,
                "patch": {
                    "center_y": 0.25, "center_z": 0.25,
                    "width_y": 0.2, "width_z": 0.2,
                },
            },
        ]
        with self.assertRaisesRegex(
                CaseConfigError,
                "3D elasticity domain_regions currently support one "
                "cantilever load case"):
            load_case(self.write_case(unsupported))

    def test_domain_regions_reject_malformed_names_roles_and_bounds(self):
        base = {
            "name": "heat-domain-region-malformed",
            "physics": "heat",
            "benchmark": "volume_to_sink",
            "mesh": {"nx": 4, "ny": 4, "width": 1.0, "height": 1.0},
            "domain_regions": [{
                "name": "fixed-rim", "role": "nondesign_solid",
                "bounds": {"x": [0.75, 1.0], "y": [0.0, 1.0]},
            }],
        }
        data = json.loads(json.dumps(base))
        data["domain_regions"][0]["name"] = "bad name"
        with self.assertRaisesRegex(CaseConfigError, "domain_regions\\[0\\].name"):
            load_case(self.write_case(data))

        data = json.loads(json.dumps(base))
        data["domain_regions"][0]["role"] = "fixed"
        with self.assertRaisesRegex(CaseConfigError, "domain_regions\\[0\\].role"):
            load_case(self.write_case(data))

        data = json.loads(json.dumps(base))
        data["domain_regions"][0]["bounds"] = {"x": [0.0, 0.5]}
        with self.assertRaisesRegex(CaseConfigError, "bounds must contain exactly"):
            load_case(self.write_case(data))

        data = json.loads(json.dumps(base))
        data["domain_regions"][0]["bounds"]["x"] = [-0.25, 0.25]
        with self.assertRaisesRegex(CaseConfigError, "must lie inside the physical mesh"):
            load_case(self.write_case(data))

    def test_heat_initial_design_is_bound_to_mesh_roles_and_order(self):
        case_data = {
            "name": "heat-initial-design",
            "physics": "heat",
            "benchmark": "volume_to_sink",
            "dimension": 2,
            "mesh": {"nx": 4, "ny": 3},
        }
        case_path = self.write_case_in_cases_directory(case_data)
        resolved = load_case(case_path)
        identity, count, order = heat_design_domain_identity(resolved, case_path)
        design_path = case_path.with_name("initial-design-test.json")
        self.addCleanup(design_path.unlink, missing_ok=True)
        document = {
            "schema_version": 1,
            "dimension": 2,
            "effective_subdivisions": [4, 3],
            "design_order": order,
            "design_domain_identity": identity,
            "values": [0.4] * count,
        }
        design_path.write_text(json.dumps(document), encoding="utf-8")
        case_data["optimization"] = {
            "initial_design_file": design_path.name,
        }
        case_path.write_text(json.dumps(case_data), encoding="utf-8")
        self.assertEqual(load_case(case_path)["optimization"]["initial_design_file"],
                         design_path.name)

        document["effective_subdivisions"] = [3, 4]
        design_path.write_text(json.dumps(document), encoding="utf-8")
        with self.assertRaisesRegex(CaseConfigError, "does not match this case"):
            load_case(case_path)

        document["effective_subdivisions"] = [4, 3]
        document["values"] = [0.4] * (count - 1)
        design_path.write_text(json.dumps(document), encoding="utf-8")
        with self.assertRaisesRegex(CaseConfigError, "exactly 12 active design values"):
            load_case(case_path)

    def test_elasticity_sand_initial_design_file_is_supported_on_generated_2d(self):
        case_path = ROOT / "cases" / "sand-sqp-elasticity-2d-8x4.json"
        case_data = json.loads(case_path.read_text(encoding="utf-8"))
        resolved = load_case(case_path)
        identity, count, order = heat_design_domain_identity(resolved, case_path)
        design_path = ROOT / "cases" / "sand-sqp-elasticity-initial-design-test.json"
        self.addCleanup(design_path.unlink, missing_ok=True)
        design_path.write_text(json.dumps({
            "schema_version": 1,
            "dimension": 2,
            "effective_subdivisions": [8, 4],
            "design_order": order,
            "design_domain_identity": identity,
            "values": [0.3] * count,
        }), encoding="utf-8")
        case_data["optimization"]["initial_design_file"] = design_path.name
        case_path_for_test = self.write_case_in_cases_directory(case_data)
        loaded = load_case(case_path_for_test)
        self.assertEqual(loaded["optimization"]["initial_design_file"],
                         design_path.name)

        heat_case = json.loads(
            (ROOT / "cases" / "sand-sqp-heat-2d.json").read_text(
                encoding="utf-8")
        )
        heat_case["optimization"]["initial_design_file"] = design_path.name
        heat_case_path = self.write_case_in_cases_directory(heat_case)
        with self.assertRaisesRegex(CaseConfigError,
                                   "initial_design_file requires"):
            load_case(heat_case_path)

    def test_heat_initial_design_maps_imported_gmsh_active_cells(self):
        case_path = ROOT / "cases" / "heat-l-shaped-32x32.json"
        case_data = json.loads(case_path.read_text(encoding="utf-8"))
        resolved = load_case(case_path)
        identity, count, order = heat_design_domain_identity(resolved, case_path)
        self.assertEqual(count, 768)
        design_path = ROOT / "cases" / "heat-l-shaped-initial-design-test.json"
        self.addCleanup(design_path.unlink, missing_ok=True)
        design_path.write_text(json.dumps({
            "schema_version": 1,
            "dimension": 2,
            "effective_subdivisions": [32, 32],
            "design_order": order,
            "design_domain_identity": identity,
            "values": [0.3] * count,
        }), encoding="utf-8")
        case_data["optimization"]["initial_design_file"] = design_path.name
        temporary_case = ROOT / "cases" / "heat-l-shaped-initial-design-case-test.json"
        self.addCleanup(temporary_case.unlink, missing_ok=True)
        temporary_case.write_text(json.dumps(case_data), encoding="utf-8")
        loaded = load_case(temporary_case)
        self.assertEqual(loaded["optimization"]["initial_design_file"],
                         design_path.name)

    def test_q2_elasticity_reference_accepts_matching_structured_initial_field(self):
        case_path = ROOT / "cases" / "elasticity-cantilever-q2-optimized-field-8x8x16.json"
        design_path = ROOT / "cases" / "elasticity-cantilever-q2-optimized-field-8x8x16-density.json"
        resolved = load_case(case_path)
        document = json.loads(design_path.read_text(encoding="utf-8"))
        self.assertEqual(resolved["physics"], "elasticity")
        self.assertEqual(resolved["run_mode"], "fixed_density_reference")
        self.assertEqual(resolved["mesh"]["effective_subdivisions"], [8, 8, 16])
        self.assertEqual(document["effective_subdivisions"], [8, 8, 16])
        self.assertEqual(document["design_order"],
                         "active_design_cells_ascending_structured_index_zyx")
        self.assertEqual(len(document["values"]), 1024)
        self.assertAlmostEqual(sum(document["values"]) / 1024, 0.4, places=9)


if __name__ == "__main__":
    unittest.main()
