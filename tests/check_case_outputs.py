from collections import Counter
import json
import math
import re
import sys
from pathlib import Path


def main(output_prefix):
    prefix = Path(output_prefix)
    resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text(encoding="utf-8"))
    history_path = Path(str(prefix) + ".csv")
    density_path = Path(str(prefix) + ".vtu")
    timing_path = Path(str(prefix) + ".timing.json")
    rows = history_path.read_text(encoding="utf-8").splitlines()
    density_output = resolved.get("outputs", {}).get("density_field", "final")
    assert density_output in {"final", "none"}
    if density_output == "final":
        vtu = density_path.read_text(encoding="utf-8")
    else:
        assert not density_path.exists()
        vtu = None
    assert resolved["name"] == prefix.name
    assert resolved["physics"] in {"elasticity", "heat"}
    if resolved["name"] == "minimal-cg-elasticity":
        assert resolved["linear_solver"] == "CG"
    response_type = resolved.get("response", {}).get("type")
    displacement_types = {"displacement_projection", "displacement_magnitude"}
    objective_column = ("objective" if resolved["physics"] == "heat" or
                        response_type in displacement_types else "compliance")
    expected_history_header = (
        f"iteration,{objective_column},volume_fraction,max_design_change,"
        "material_interpolation,material_parameter,projection_beta,gray_fraction"
    )
    if resolved["physics"] == "elasticity":
        displacement_column = ("displacement_magnitude" if response_type == "displacement_magnitude" or
                               any(c["type"] == "displacement_magnitude"
                                   for c in resolved.get("constraints", [])) else "displacement_projection")
        expected_history_header += (
            ",beso_local_volume_multiplier_before_update"
            ",beso_local_volume_ks_violation"
            ",beso_local_volume_max_local_fraction"
            f",{displacement_column},displacement_constraint_residual"
        )
    expected_history_header += ",regularization_weight"
    expected_history_columns = len(expected_history_header.split(","))
    assert rows[0] == expected_history_header
    completed_iterations = int(rows[-1].split(",", maxsplit=1)[0])
    maximum_iterations = resolved["optimization"]["iterations"]
    tolerance = resolved["optimization"].get("change_tolerance", 0.0)
    beso_window = resolved["optimization"].get("beso_stability_window", 0)
    is_beso = resolved.get("optimizer") in {"BESO", "BESO_CONNECTED"}
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    if resolved.get("optimizer") == "ESO":
        opt = resolved["optimization"]
        cells = math.prod(resolved["mesh"]["effective_subdivisions"])
        target = math.floor(cells * opt["volume_fraction"] + 1e-12)
        budget = math.floor(cells * min(.02, opt["move_limit"]) + 1e-12)
        needed = (cells - target + budget - 1) // budget if target < cells else 0
        assert completed_iterations == min(needed, maximum_iterations)
        assert len(rows) == completed_iterations + 2
        assert summary["stop_reason"] == ("eso_target_volume" if needed <= maximum_iterations
                                          else "iteration_limit")
        retained = cells
        for i, line in enumerate(rows[1:]):
            values = line.split(",")
            count = max(target, cells - i * budget)
            assert int(values[0]) == i and float(values[7]) == 0
            assert math.isclose(float(values[2]), count / cells, rel_tol=0, abs_tol=1e-10)
            assert math.isclose(float(values[3]), (retained-count) / cells, rel_tol=0, abs_tol=1e-12)
            retained = count
    elif tolerance > 0.0:
        assert 1 <= completed_iterations <= maximum_iterations
        assert len(rows) == completed_iterations + 2
        assert float(rows[-1].split(",")[3]) <= tolerance
    elif is_beso and summary["stop_reason"] == "beso_cycle":
        assert 2 <= completed_iterations <= maximum_iterations
        assert len(rows) == completed_iterations + 2
        cycle_start = summary.get("cycle_start_iteration")
        cycle_period = summary.get("cycle_period")
        assert type(cycle_start) is int and cycle_start >= 0
        assert type(cycle_period) is int and cycle_period >= 2
        assert cycle_start + cycle_period == completed_iterations
    elif is_beso and beso_window > 0:
        assert 1 <= completed_iterations <= maximum_iterations
        assert len(rows) == completed_iterations + 2
    else:
        assert completed_iterations == maximum_iterations
        assert len(rows) == maximum_iterations + 2
    assert summary["schema_version"] == 1
    assert summary["physics"] == resolved["physics"]
    assert summary["filter_storage"] == resolved["optimization"]["filter_storage"]
    assert type(summary.get("optimization_dofs")) is int
    assert summary["optimization_dofs"] > 0
    degree = resolved["discretization"]["polynomial_degree"]
    subdivisions = resolved["mesh"]["effective_subdivisions"]
    expected_dofs = math.prod(degree * cells + 1 for cells in subdivisions)
    if resolved["physics"] == "elasticity":
        expected_dofs *= resolved["dimension"]
    assert summary["optimization_dofs"] == expected_dofs
    assert type(summary.get("filter_neighbor_count")) is int
    assert summary["filter_neighbor_count"] >= 0
    if (resolved["optimization"]["filter_radius"] == 0.0 or
            resolved["optimization"]["filter_storage"] == "on_the_fly"):
        assert summary["filter_neighbor_count"] == 0
    else:
        assert summary["filter_neighbor_count"] > 0
    assert summary["iterations"] == completed_iterations
    assert summary["stop_reason"] in {
        "iteration_limit", "change_tolerance", "beso_stability_window",
        "beso_cycle", "eso_target_volume",
    }
    if summary.get("best_design_restored"):
        assert is_beso
        selected_iteration = summary.get("best_design_iteration")
        assert type(selected_iteration) is int
        assert 1 <= selected_iteration <= completed_iterations
        selected_rows = [
            line.split(",") for line in rows[1:]
            if int(line.split(",", maxsplit=1)[0]) == selected_iteration
        ]
        assert selected_rows
        assert math.isclose(
            float(selected_rows[-1][1]), summary["final_objective"],
            rel_tol=1e-11, abs_tol=1e-12,
        )
    supports_change_tolerance = (
        resolved["physics"] in {"elasticity", "heat"} and
        resolved["dimension"] in {2, 3}
    )
    if summary["stop_reason"] == "eso_target_volume":
        assert resolved["optimizer"] == "ESO"
    elif summary["stop_reason"] == "beso_cycle":
        assert is_beso
    elif summary["stop_reason"] == "beso_stability_window":
        assert is_beso and beso_window > 0
        target_cells = math.floor(
            resolved["optimization"]["volume_fraction"] * math.prod(subdivisions) + 1e-12
        )
        target_fraction = target_cells / math.prod(subdivisions)
        stable_rows = rows[-beso_window:]
        assert len(stable_rows) == beso_window
        assert all(float(row.split(",")[3]) == 0.0 and
                   math.isclose(float(row.split(",")[2]), target_fraction,
                                rel_tol=0.0, abs_tol=1e-12)
                   for row in stable_rows)
    else:
        expected_stop_reason = (
            "change_tolerance"
            if (supports_change_tolerance and tolerance > 0.0 and
                float(rows[-1].split(",")[3]) <= tolerance)
            else "iteration_limit"
        )
        assert summary["stop_reason"] == expected_stop_reason
    objective_column_index = 1
    selected_output_row = rows[-1].split(",")
    if summary.get("best_design_restored"):
        selected_output_row = selected_rows[-1]
    assert math.isclose(
        summary["final_objective"], float(selected_output_row[objective_column_index]),
        rel_tol=1e-12, abs_tol=1e-14,
    )
    assert math.isclose(
        summary["volume_fraction"], float(selected_output_row[2]),
        rel_tol=1e-12, abs_tol=1e-14,
    )
    design = resolved["optimization"]
    assert design["design_filter"] in {
        "identity", "one_field_sensitivity", "two_field_density",
        "three_field_projected",
    }
    if design["design_filter"] == "identity":
        assert design["filter_radius"] == 0.0
    else:
        assert design["filter_radius"] > 0.0
    for row in rows[1:]:
        values = row.split(",")
        assert len(values) == expected_history_columns
        assert values[4] == design["material_interpolation"]
        assert 0.0 <= float(values[7]) <= 1.0
        completed = int(values[0])
        steps = design["regularization_continuation_iterations"]
        start = design["regularization_weight"]
        end = design["regularization_weight_final"]
        fraction = min(completed, steps) / steps if steps else 0.0
        assert math.isclose(float(values[-1]), start + fraction * (end - start),
                            rel_tol=1e-12, abs_tol=1e-15)
        if design["material_interpolation"] == "RAMP":
            steps = design["ramp_parameter_continuation_iterations"]
            start = design["ramp_parameter"]
            end = design["ramp_parameter_final"]
            fraction = min(completed, steps) / steps if steps else 0.0
            expected_parameter = start + fraction * (end - start)
        else:
            steps = design["penalty_continuation_iterations"]
            start = design["penalty"]
            end = design["penalty_final"]
            fraction = min(completed, steps) / steps if steps else 0.0
            expected_parameter = start + fraction * (end - start)
        assert math.isclose(float(values[5]), expected_parameter, rel_tol=1e-12)
        if design["projection_mode"] == "robust_three_field":
            assert math.isclose(
                float(values[2]), design["volume_fraction"],
                rel_tol=0.0, abs_tol=1e-6,
            )
        if design["design_filter"] == "three_field_projected":
            steps = design["projection_beta_continuation_iterations"]
            start = design["projection_beta"]
            end = design["projection_beta_final"]
            fraction = min(completed, steps) / steps if steps else 0.0
            expected_beta = start + fraction * (end - start)
        else:
            expected_beta = 0.0
        assert math.isclose(float(values[6]), expected_beta, rel_tol=1e-12)
    if vtu is not None:
        assert "<VTKFile" in vtu and 'Name="density"' in vtu
    timing = json.loads(timing_path.read_text(encoding="utf-8"))
    assert timing["schema_version"] == 2
    seconds = timing["seconds"]
    for field in (
        "application_initialization",
        "optimization_call",
        "optimization_loop",
        "output_files",
    ):
        assert math.isfinite(seconds[field]) and seconds[field] >= 0.0
    assert seconds["optimization_loop"] <= seconds["optimization_call"]
    for field in (
        "model_setup",
        "projection_volume_correction",
        "gradient_evaluation",
        "optimizer_update",
    ):
        assert math.isfinite(seconds[field]) and seconds[field] >= 0.0
    tolerance = max(1e-9, seconds["optimization_call"] * 1e-9)
    assert seconds["model_setup"] <= seconds["optimization_call"] - seconds["optimization_loop"] + tolerance
    assert seconds["projection_volume_correction"] <= seconds["optimization_call"] + tolerance
    assert seconds["gradient_evaluation"] <= seconds["optimization_call"] + tolerance
    assert seconds["optimizer_update"] <= seconds["optimization_loop"] + tolerance
    requires_solve_trace = (
        (resolved["physics"] == "elasticity" and
         resolved["dimension"] in {2, 3} and
         resolved.get("benchmark") == "cantilever") or
        (resolved["physics"] == "heat" and resolved["dimension"] in {2, 3})
    )
    if requires_solve_trace:
        solve_path = Path(str(prefix) + ".linear-solves.csv")
        solve_rows = solve_path.read_text(encoding="utf-8").splitlines()
        assert solve_rows[0] == (
            "evaluation,optimization_iteration,phase,solve_role,iterations,"
            "relative_true_residual,preconditioner_setup_seconds,"
            "preconditioner_apply_seconds"
        )
        assert len(solve_rows) >= len(rows)
        expected_roles = (
            {"state_for_compliance"}
            if resolved["physics"] == "elasticity" else
            {"state_for_response"}
        )
        if (resolved["physics"] == "heat" and
                resolved.get("response", {}).get("type") == "mean_temperature"):
            expected_roles.add("adjoint_for_temperature_response")
        elasticity_roles = Counter()
        if resolved["physics"] == "elasticity" and resolved["dimension"] == 2:
            loads = resolved.get("load", {}).get("cases") or [{"name": "default"}]
            limits = list(resolved.get("constraints", []))
            if response_type in displacement_types:
                limits.append(resolved["response"])
            for limit in limits:
                if limit["type"] in displacement_types:
                    role = "adjoint_for_displacement_projection"
                elif limit["type"] == "ks_maximum_von_mises_stress":
                    role = "adjoint_for_ks_maximum_von_mises_stress"
                else:
                    continue
                elasticity_roles[role] += sum(
                    limit.get("load_case", load["name"]) == load["name"] for load in loads)
            if elasticity_roles:
                elasticity_roles["state_for_compliance"] = len(loads)
                expected_roles.update(elasticity_roles)
        previous_evaluation = -1
        group = {}
        groups = []
        for row in solve_rows[1:]:
            values = row.split(",")
            assert len(values) == 8
            evaluation = int(values[0])
            assert evaluation >= 0
            assert values[2] in {
                "initial_design", "pre_update_projected_design", "updated_design",
                "best_beso_design_reanalysis", "gcmma_conservative_candidate",
            }
            assert values[3] in expected_roles
            assert int(values[4]) >= 1
            residual = float(values[5])
            assert math.isfinite(residual) and residual >= 0.0
            assert math.isfinite(float(values[6])) and float(values[6]) >= 0.0
            assert math.isfinite(float(values[7])) and float(values[7]) >= 0.0
            if resolved["name"] == "minimal-cg-elasticity":
                assert float(values[6]) == 0.0
            tolerance = resolved["solver_options"]["relative_tolerance"]
            assert residual <= max(10.0 * tolerance, 1e-12)
            if evaluation != previous_evaluation:
                if group:
                    groups.append(group)
                assert evaluation == previous_evaluation + 1
                group = {
                    "optimization_iteration": int(values[1]),
                    "phase": values[2],
                    "roles": Counter(),
                }
                previous_evaluation = evaluation
            assert int(values[1]) == group["optimization_iteration"]
            assert values[2] == group["phase"]
            group["roles"][values[3]] += 1
        if group:
            groups.append(group)
        assert groups
        assert groups[0]["optimization_iteration"] == 0
        assert groups[0]["phase"] == "initial_design"
        if elasticity_roles:
            # The elasticity trace assigns a separate evaluation ID to each
            # solve. Check the requested state and adjoint counts per update.
            counts = [Counter() for _ in range(completed_iterations+1)]
            for group in groups:
                iteration = group["optimization_iteration"]
                assert 0 <= iteration <= completed_iterations
                counts[iteration].update(group["roles"])
            assert all(actual == elasticity_roles for actual in counts)
        else:
            # A heat evaluation groups every named load under the same
            # evaluation ID. Elasticity assigns one ID per state solve.
            multiplicity = (max(1, len(resolved["load"]["cases"]))
                            if resolved["physics"] == "heat" else 1)
            expected = Counter({role: multiplicity for role in expected_roles})
            assert all(group["roles"] == expected for group in groups)
        if resolved["optimizer"] == "GCMMA":
            candidate_iterations = {
                group["optimization_iteration"] for group in groups
                if group["phase"] == "gcmma_conservative_candidate"
            }
            assert candidate_iterations == set(range(1, completed_iterations + 1))
            cases = max(1, len(resolved["load"]["cases"]))
            candidates = Counter()
            accepted = Counter()
            for group in groups:
                iteration = group["optimization_iteration"]
                if group["phase"] == "gcmma_conservative_candidate":
                    candidates[iteration] += sum(group["roles"].values())
                else:
                    assert group["phase"] == ("updated_design" if iteration else "initial_design")
                    accepted[iteration] += sum(group["roles"].values())
            assert accepted == Counter({i: cases for i in range(completed_iterations + 1)})
            assert all(count % cases == 0 and 1 <= count // cases <= 21
                       for count in candidates.values())
            # Independent first-step primal solves in benchmarks/check_gcmma_loads.py.
            expected_first = {"gcmma-elasticity-loads-2d": 9, "gcmma-heat-loads-2d": 7}
            if resolved["name"] in expected_first:
                assert candidates[1] == cases * expected_first[resolved["name"]]
            final_volume = float(rows[-1].split(",")[2])
            target_volume = resolved["optimization"]["volume_fraction"]
            assert final_volume <= target_volume + 1e-8
    if resolved["dimension"] == 3 and vtu is not None:
        piece = re.search(r'<Piece\b[^>]*NumberOfCells="(\d+)"', vtu)
        expected_cells = math.prod(resolved["mesh"]["effective_subdivisions"])
        assert piece is not None and int(piece.group(1)) == expected_cells
    if resolved["name"] == "elasticity-cantilever-16x16x32":
        assert resolved["mesh"]["nx"] == 16
        assert resolved["mesh"]["ny"] == 16
        assert resolved["mesh"]["nz"] == 32
        assert resolved["operator_representation"] == "matrix_free"
        assert resolved["linear_solver"] == "CGJacobi"
        last_values = rows[-1].split(",")
        assert math.isfinite(float(last_values[1])) and float(last_values[1]) > 0.0
        assert math.isclose(float(last_values[2]), 0.4, rel_tol=0.0, abs_tol=1e-6)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: check_case_outputs.py OUTPUT_PREFIX")
    main(sys.argv[1])
