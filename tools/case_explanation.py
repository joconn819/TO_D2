"""Human-readable conventions and selected options for validated cases."""


def _generated_geometry(case, axes):
    """Map normalized data to physical coordinates without allocating a mesh."""
    mesh = case["mesh"]
    lower = dict(zip(axes, mesh["origin"]))
    size = dict(zip(axes, (mesh["width"], mesh["height"], mesh.get("depth"))))
    counts = dict(zip(axes, mesh["effective_subdivisions"]))
    load = case["load"]

    def physical(ranges):
        return {a: [lower[a] + size[a]*t for t in interval]
                for a, interval in ranges.items()}

    def interval(spec, axis):
        center = spec["center_"+axis]
        half = spec["width_"+axis] / 2
        return [center-half, center+half]

    def face_cells(axis, span):
        # Closed center interval with the same midpoint fallback as the FE model.
        from bisect import bisect_left, bisect_right
        n = counts[axis]

        def center(index):
            return (index + .5) / n

        first = bisect_left(range(n), span[0], key=center)
        last = bisect_right(range(n), span[1], key=center) - 1
        if last < first:
            first = last = min(n-1, int(.5 * sum(span) * n))
        return [first, last]

    bounds = physical({axis: [0., 1.] for axis in axes})
    result = {"bounds": bounds, "cell_spacing": {a: size[a]/counts[a] for a in axes},
              "material_regions": {r["name"]: r["bounds"] for r in case["domain_regions"]}}
    benchmark = case["benchmark"]
    if benchmark in ("mbb_half", "mbb_full"):
        x, y = bounds["x"], bounds["y"]
        if benchmark == "mbb_half":
            result["boundary_conditions"] = {
                "horizontal_support_x": x[0], "point_load": [x[0], y[0]],
                "vertical_roller": [x[1], y[1]]}
        else:
            result["boundary_conditions"] = {
                "pin": [x[0], y[0]], "point_load": [lower["x"] + size["x"]/2, y[1]],
                "vertical_roller": [x[1], y[0]]}
        return result

    regions = []
    for item in load["cases"] or [load]:
        details = {"name": item.get("name", "default")}
        if case["physics"] == "heat":
            if item.get("sink_patch"):
                sinks = [item["sink_patch"]["ranges"]]
            elif len(axes) == 3:
                sinks = [load["sink_patch_3d"]["ranges"]]
            else:
                sinks = [{"y": interval(s, "y")} for s in load["sinks"] or [load["sink"]]]
            details["sinks"] = [
                {"x": bounds["x"][0], "requested_ranges": physical(ranges),
                 "face_cell_indices_inclusive": {
                     a: face_cells(a, span) for a, span in ranges.items()}}
                for ranges in sinks]
            if item.get("boundary_fluxes"):
                import math
                details["boundary_heat_input"] = {
                    face: flux * math.prod(size[a] for a in axes if a != face[0])
                    for face, flux in item["boundary_fluxes"].items()}
            details["sources"] = {r["name"]: physical(r["bounds"])
                                  for r in item.get("source_regions", [])}
        elif benchmark == "cantilever":
            if load["cases"]:
                details["objective_coefficient"] = (
                    float(item["name"] == load["objective_case"])
                    if load["aggregation"] == "single" else
                    item["weight"] if load["aggregation"] == "weighted_sum" else "candidate_maximum")
                details["response_limits"] = [
                    {**c, **({"load_aggregation": c.get("load_aggregation", "weighted_sum")}
                             if "load_case" not in c else {})}
                    for c in case["constraints"] if c.get("load_case", item["name"]) == item["name"]]
            if "support" in item:
                traction = item["traction"]
                tangent = "y" if traction["side"] in ("left", "right") else "x"
                details.update(clamp_face=item["support"], traction_face=traction["side"],
                               traction_vector=traction["vector"],
                               traction_ranges=physical({tangent: traction["range"]}))
            else:
                patch = item.get("patch", load["patch"])
                details["vertical_traction"] = item["vertical_traction"]
                details["clamp_x"] = bounds["x"][0]
                details["traction_x"] = bounds["x"][1]
                details["traction_ranges"] = physical({a: interval(patch, a) for a in axes[1:]})
        regions.append(details)
    result["loads"] = regions
    region = case["response"]["region"]
    if region["name"]:
        result["response_region"] = physical(
            {a: [region[a+"_min"], region[a+"_max"]] for a in axes})
    return result


def explain_model(case):
    mesh = case["mesh"]
    generated = mesh["type"] in ("generated_rectangle", "generated_box")
    axes = ["x", "y", "z"][:case["dimension"]]
    conventions = {
        "units": (
            "Use a consistent unit system for geometry, material properties, loads "
            "and responses. The case runner does not convert units. "
            "realization.units labels exported geometry."
        ),
        "axes": axes,
        "volume_fraction": (
            "Design material volume divided by design-domain volume; "
            "fixed solid and void are excluded from the denominator."
            if case["domain_regions"] or "domain_role_codes_yx" in mesh else
            "Material volume divided by the design-domain volume."
        ),
    }
    if generated:
        conventions["geometry"] = "Mesh origin and extents use physical coordinates."
        conventions["domain_regions"] = (
            "Physical coordinate bounds must align with cell faces. "
            "Unassigned cells are designable; overlapping regions are rejected."
        )
        conventions["load_and_response"] = (
            "Built-in patch centers and widths, heat source boxes, and supported "
            "displacement points use coordinates normalized to the mesh extents. "
            "Filter radius uses physical length."
        )
        if any("support" in item for item in case["load"]["cases"]):
            conventions["explicit_faces"] = (
                "Clamp both components along the entire support edge. Traction components "
                "use global x and y. Ranges increase along the normalized tangential axis.")
        if any("region" in c and c["type"] == "ks_maximum_von_mises_stress"
               for c in case["constraints"]):
            conventions["stress_region"] = (
                "Include cells whose centers fall in the closed normalized box "
                "[x_min, x_max, y_min, y_max]. Sample stress only in those cells.")
        if case["load"].get("sampled_body_force"):
            conventions["sampled_body_force"] = (
                "Global Cartesian force per unit volume on a physical-coordinate "
                "bilinear grid aligned with mesh faces. Plane strain uses unit thickness. "
                "The body force is added to the specified end traction."
            )
        if case["load"].get("boundary_fluxes"):
            conventions["boundary_fluxes"] = (
                "Constant heat flux per unit boundary " +
                ("area" if case["dimension"] == 3 else "length") +
                " on each selected full face. Positive values enter the domain. The sink is on x_min."
            )
        if case["response"]["type"] == "displacement_projection":
            conventions["displacement_objective"] = (
                "Minimize the signed displacement along the unit direction at "
                "the normalized point, divided by the supplied scale."
            )
        if any(item.get("boundary_fluxes") for item in case["load"]["cases"]):
            conventions["case_boundary_fluxes"] = (
                "Each heat load case supplies its own full-face fluxes. "
                "Positive flux enters the domain. Omitted faces are insulated."
            )
        if case["material_table"]:
            conventions["materials"] = (
                "Named regions use their assigned material. Unassigned cells "
                "use the default material. The property floor scales with "
                "each assigned material."
            )
    elif mesh["type"] == "gmsh":
        conventions["geometry"] = (
            "Imported mesh coordinates follow the mesh file. Physical group names "
            "identify mapped cell and boundary groups where supported."
        )
    else:
        conventions["geometry"] = (
            "The sampled geometry file defines the level set in physical coordinates."
        )
    return {
        **({"physical_geometry": _generated_geometry(case, axes)} if generated else {}),
        "selected": {
            "physics": case["physics"], "dimension": case["dimension"],
            "benchmark": case["benchmark"], "formulation": case["formulation"],
            "backend": case["backend"], "operator": case["operator_representation"],
            "linear_solver": case["linear_solver"], "preconditioner": case["preconditioner"],
            "optimizer": case["optimizer"], "response": case["response"]["type"],
            "mesh_type": mesh["type"],
            "effective_subdivisions": mesh["effective_subdivisions"],
            "polynomial_degree": case["discretization"]["polynomial_degree"],
            "kinematics": (case["discretization"]["kinematics"]
                           if case["physics"] == "elasticity" and case["dimension"] == 2
                           else None),
            "load_cases": [item["name"] for item in case["load"]["cases"]],
            "constraints": [item["type"] for item in case["constraints"]],
            "domain_regions": [item["name"] for item in case["domain_regions"]],
            "material_table": sorted(case["material_table"]),
            "material_interpolation": case["optimization"]["material_interpolation"],
            "design_filter": case["optimization"]["design_filter"],
        },
        "conventions": conventions,
        "preflight": (
            "Case validation has checked the selected combination. "
            "The report does not allocate a finite-element mesh."
        ),
    }
