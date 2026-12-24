#!/usr/bin/env python3
"""Independent Q1 reanalysis of a planar solid with regional materials."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

try:
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
except ImportError:
    print("Regional solid reanalysis requires NumPy and SciPy. "
          "Run topd2.py with the reference Python environment.", file=sys.stderr)
    sys.exit(1)

from regional_solid_q1 import regional_fields


def analyse(case_path, profile_path, connected_mask=False):
    case = json.loads(case_path.read_text(encoding="utf-8"))
    profile = json.loads(profile_path.read_text(encoding="utf-8"))
    mesh = case["mesh"]
    nx, ny = mesh["effective_subdivisions"][:2]
    expected_run_id = case["name"] + ("-connected-mask" if connected_mask else "")
    if connected_mask and case["physics"] != "heat":
        raise ValueError("connected-mask analysis requires heat")
    if connected_mask and case["load"].get("source_regions"):
        raise ValueError("connected-mask analysis requires a uniform heat source")
    if (case["dimension"] != 2 or mesh["type"] != "generated_rectangle" or
            profile["format"] != "TO_D2_PLANAR_PROFILE" or
            profile["source_run_id"] != expected_run_id or
            profile["mesh_dimensions"] != [nx, ny] or
            not np.allclose(profile["origin"], mesh["origin"][:2], rtol=0, atol=1e-12) or
            not np.allclose(profile["dimensions"], [mesh["width"], mesh["height"]],
                            rtol=1e-12, atol=0)):
        raise ValueError("profile does not match the resolved case")
    raw = np.asarray(profile["mask"])
    if raw.shape != (ny, nx) or not np.all((raw == 0) | (raw == 1)):
        raise ValueError("invalid planar mask")
    mask = raw.astype(bool)
    scales, roles, names = regional_fields(case)
    if not mask.any() or np.any(mask & (roles == 2)) or np.any(~mask & (roles == 1)):
        raise ValueError("realization conflicts with a fixed solid or void region")
    heat = case["physics"] == "heat"
    hx, hy = mesh["width"] / nx, mesh["height"] / ny
    corners = ((0, 0), (1, 0), (0, 1), (1, 1))
    def elastic_matrix(nu):
        lam = nu / ((1 + nu) * (1 - 2 * nu))
        mu = 1 / (2 * (1 + nu))
        constitutive = np.array([[lam + 2 * mu, lam, 0],
                                 [lam, lam + 2 * mu, 0], [0, 0, mu]])
        return element_matrix(constitutive)[0]

    def element_matrix(constitutive=None):
        nd = 1 if constitutive is None else 2
        local = np.zeros((4 * nd, 4 * nd))
        source = np.zeros(4)
        for xi in (.5 - .5 / math.sqrt(3), .5 + .5 / math.sqrt(3)):
            for eta in (.5 - .5 / math.sqrt(3), .5 + .5 / math.sqrt(3)):
                gradients = []
                for x, y in corners:
                    fx, fy = (xi if x else 1 - xi), (eta if y else 1 - eta)
                    gradients.append(((1 if x else -1) * fy / hx,
                                      (1 if y else -1) * fx / hy))
                gradients = np.asarray(gradients)
                weight = hx * hy / 4
                if constitutive is None:
                    local += gradients @ gradients.T * weight
                    source += np.array([(xi if x else 1 - xi) * (eta if y else 1 - eta)
                                        for x, y in corners]) * weight
                    continue
                b = np.zeros((3, 8))
                b[0, 0::2] = gradients[:, 0]
                b[1, 1::2] = gradients[:, 1]
                b[2, 0::2] = gradients[:, 1]
                b[2, 1::2] = gradients[:, 0]
                local += b.T @ constitutive @ b * weight
        return local, source

    nd = 1 if heat else 2
    if heat:
        local, source = element_matrix()
    else:
        local_by_name = {
            name: elastic_matrix(case["material"]["poisson_ratio"] if name == "default" else
                                 case["material_table"][name]["poisson_ratio"])
            for name in set(names[mask])
        }
    prop = "thermal_conductivity" if heat else "young_modulus"
    rows, cols, values = [], [], []
    size = nd * (nx + 1) * (ny + 1)
    rhs = np.zeros(size)
    for j, i in zip(*np.nonzero(mask)):
        nodes = [(j + y) * (nx + 1) + i + x for x, y in corners]
        dofs = np.array([nd * n + c for n in nodes for c in range(nd)])
        rows.extend(np.repeat(dofs, len(dofs)))
        cols.extend(np.tile(dofs, len(dofs)))
        cell_matrix = local if heat else local_by_name[names[j, i]]
        values.extend((cell_matrix * case["material"][prop] * scales[j, i]).ravel())
        if heat:
            rhs[dofs] += source * case["load"]["heat_source"]
    matrix = coo_matrix((values, (rows, cols)), shape=(size, size)).tocsr()
    fixed = np.zeros(size, dtype=bool)
    sink_nodes = []
    if heat:
        rows_expected = set()
        sinks = case["load"]["sinks"] or [case["load"]["sink"]]
        for sink in sinks:
            lo = sink["center_y"] - sink["width_y"] / 2
            hi = sink["center_y"] + sink["width_y"] / 2
            selected = [j for j in range(ny) if lo <= (j + .5) / ny <= hi]
            rows_expected.update(selected or [min(ny - 1, int((lo + hi) * .5 * ny))])
        rows_found = set()
        for attachment in profile["attachments"]:
            if attachment["kind"] != "sink" or attachment["side"] != "left":
                raise ValueError("heat solid requires left sink attachments")
            attachment_nodes = set()
            for x, y in attachment["cells"]:
                if x != 0 or not 0 <= y < ny or not mask[y, x]:
                    raise ValueError("sink attachment is missing")
                if y in rows_found:
                    raise ValueError("duplicate sink attachment")
                rows_found.add(y)
                fixed[y * (nx + 1)] = fixed[(y + 1) * (nx + 1)] = True
                attachment_nodes.update((y * (nx + 1), (y + 1) * (nx + 1)))
            if any(attachment_nodes.intersection(nodes) for nodes in sink_nodes):
                raise ValueError("heat sink attachments share nodes")
            sink_nodes.append(attachment_nodes)
        if rows_found != rows_expected:
            raise ValueError("profile sink differs from the resolved case")
    else:
        if not mask[:, 0].all():
            raise ValueError("solid does not preserve the entire support")
        for j in range(ny + 1):
            n = j * (nx + 1)
            fixed[2 * n:2 * n + 2] = True
        patch = case["load"]["patch"]
        lo = patch["center_y"] - patch["width_y"] / 2
        hi = patch["center_y"] + patch["width_y"] / 2
        for j in range(ny):
            a, b = max(lo, j / ny), min(hi, (j + 1) / ny)
            if b <= a + 1e-14:
                continue
            if not mask[j, nx - 1]:
                raise ValueError("solid does not preserve the entire traction patch")
            midpoint = ((a + b) * .5 * ny) - j
            force = case["load"]["vertical_traction"] * (b - a) * mesh["height"]
            for node, weight in ((j, 1 - midpoint), (j + 1, midpoint)):
                rhs[2 * (node * (nx + 1) + nx) + 1] += force * weight
    if not fixed.any():
        raise ValueError("no fixed boundary nodes")
    active = matrix.diagonal() > 0
    if np.any((~active) & (rhs != 0)):
        raise ValueError("load acts outside the solid")
    free = active & ~fixed
    solution = np.zeros(size)
    solution[free] = spsolve(matrix[free][:, free], rhs[free])
    if not np.isfinite(solution).all():
        raise ArithmeticError("non-finite solid solution")
    residual = matrix @ solution - rhs
    error = float(np.linalg.norm(residual[free]) / max(np.linalg.norm(rhs[free]), 1e-30))
    balance = float(abs(residual[fixed].sum() + rhs.sum()) / max(abs(rhs.sum()), 1e-30)) if heat else float(
        abs(residual[1::2][fixed[1::2]].sum() + rhs[1::2].sum()) /
        max(abs(rhs[1::2].sum()), 1e-30))
    if error > 1e-8 or balance > 1e-7:
        raise ArithmeticError("solid residual or balance gate failed")
    metrics = {"thermal_compliance" if heat else "compliance": float(rhs @ solution),
               "relative_free_residual": error, "relative_balance_error": balance,
               "free_dofs": int(free.sum())}
    if heat:
        metrics.update(maximum_temperature=float(solution.max()),
                       generated_heat=float(rhs.sum()),
                       sink_heat_rates=[float(-residual[list(nodes)].sum())
                                        for nodes in sink_nodes])
    return {"schema_version": 1, "method": "independent_scipy_q1_regional_planar_solid",
            "physics": case["physics"], "metrics": metrics,
            "resolved_case_sha256": hashlib.sha256(case_path.read_bytes()).hexdigest(),
            "profile_sha256": hashlib.sha256(profile_path.read_bytes()).hexdigest(),
            "retained_cells_by_material": {
                name: int(np.count_nonzero(mask & (names == name))) for name in sorted(set(names[mask]))}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "profile", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--connected-mask", action="store_true",
                        help="accept the connected heat mask run ID")
    args = parser.parse_args()
    try:
        result = analyse(args.case, args.profile, args.connected_mask)
        args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")
    except (OSError, ValueError, ArithmeticError, RuntimeError) as error:
        print(f"regional solid reanalysis failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
