#!/usr/bin/env python3
"""Prolong compact, unfiltered Gmsh bracket designs on matching nested regions."""
import argparse
import json
import math
from pathlib import Path

from case_config import bracket_filtered_volume, load_case, structured_design_domain_identity


def transfer(source, raw, target):
    coarse, fine = load_case(source), load_case(target)
    for case in (coarse, fine):
        if (case["benchmark"] != "l_bracket" or case["dimension"] != 2 or
                not case["mesh"].get("gmsh_design_roles")):
            raise ValueError("expected a tagged 2D Gmsh bracket")
    a, b = coarse["mesh"], fine["mesh"]
    if (b["nx"] % a["nx"] or b["ny"] % a["ny"] or
            (a["nx"], a["ny"]) == (b["nx"], b["ny"])):
        raise ValueError("target must be a strict integer refinement")
    sx, sy = b["nx"]//a["nx"], b["ny"]//a["ny"]
    doc = json.loads(raw.read_text())
    identity, count, order = structured_design_domain_identity(coarse, source)
    if (doc.get("schema_version") != 1 or doc.get("dimension") != 2 or
            doc.get("effective_subdivisions") != [a["nx"], a["ny"]] or
            doc.get("design_domain_identity") != identity or doc.get("design_order") != order or
            not isinstance(doc.get("values"), list) or len(doc["values"]) != count or
            any(type(v) not in (int, float) or not math.isfinite(v) or
                not max(c["optimization"]["minimum_density"] for c in (coarse, fine)) <= v <= 1
                for v in doc["values"])):
        raise ValueError("source design identity, ordering or values do not match")
    if coarse["material"] != fine["material"] or coarse["material_table"] != fine["material_table"]:
        raise ValueError("regional materials differ")
    if sorted(coarse["domain_regions"], key=lambda r: r["name"]) != sorted(
            fine["domain_regions"], key=lambda r: r["name"]):
        raise ValueError("physical group assignment changed")
    for name in ("clamp_group", "load_group"):
        def adjacent(mesh):
            group = next(g for g in mesh["gmsh_boundary_groups"] if g["name"] == mesh[name])
            return group["measure"], set(map(tuple, group["active_cells_xy"]))
        old_length, old_cells = adjacent(a)
        new_length, new_cells = adjacent(b)
        if (a[name] != b[name] or not math.isclose(old_length, new_length) or
                old_cells != {(x//sx, y//sy) for x, y in new_cells}):
            raise ValueError("boundary attachment changed")
    source_values = iter(doc["values"])
    by_cell = {(x, y): next(source_values) for x, y in a["active_cells_xy"]
               if a["domain_role_codes_yx"][y*a["nx"]+x] == 0}
    values = []
    for y, row in enumerate(b["physical_groups_yx"]):
        for x, group in enumerate(row):
            i, j = x//sx, y//sy
            code = b["domain_role_codes_yx"][y*b["nx"]+x]
            if (group != a["physical_groups_yx"][j][i] or
                    code != a["domain_role_codes_yx"][j*a["nx"]+i]):
                raise ValueError("refinement changes a physical group or cell role")
            if code == 0:
                values.append(by_cell[i, j])
    identity, count, order = structured_design_domain_identity(fine, target)
    if not len(values) == count == len(doc["values"])*sx*sy:
        raise ValueError("refinement loses design cells")
    # Prolongation preserves raw volume, but H changes at finer resolution.
    # Move towards the lower bounds only when necessary for physical volume.
    opt = fine["optimization"]
    fraction = bracket_filtered_volume(b, opt, values)
    if fraction > opt["volume_fraction"]:
        lower = bracket_filtered_volume(b, opt)
        if lower > opt["volume_fraction"]:
            raise ValueError("the target has no feasible design")
        alpha = (opt["volume_fraction"]-lower)/(fraction-lower)
        floor = opt["minimum_density"]
        values = [floor + alpha*(v-floor) for v in values]
    return dict(schema_version=1, dimension=2, effective_subdivisions=[b["nx"], b["ny"]],
                design_domain_identity=identity, design_order=order, values=values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "raw", "target", "output"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    result = transfer(args.source, args.raw, args.target)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
