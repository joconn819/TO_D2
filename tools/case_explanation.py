"""Human-readable conventions and selected options for validated cases."""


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
        if case["load"].get("sampled_body_force"):
            conventions["sampled_body_force"] = (
                "Global Cartesian force per unit volume on a physical-coordinate "
                "bilinear grid aligned with mesh faces. Plane strain uses unit thickness. "
                "The body force is added to the specified end traction."
            )
        if case["load"].get("boundary_fluxes"):
            conventions["boundary_fluxes"] = (
                "Constant heat flux per unit boundary length on each selected full "
                "face. Positive values enter the domain. The sink is on x_min."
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
