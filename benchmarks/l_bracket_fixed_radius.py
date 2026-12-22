#!/usr/bin/env python3
"""Independently solve the fixed-radius plane-stress bracket and compare grids."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from l_bracket_stress_reference import LBracket, von_mises

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from compare_l_bracket_stress_2d import compare, read_field


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def reference(model, stiffness, panel=None):
    modulus = 70e9 * stiffness
    force = 200e3 * model.force
    values = (modulus[:, None, None] * model.ke).ravel()
    matrix = coo_matrix((values, (model.rows, model.cols)),
                        shape=(model.size, model.size)).tocsc()
    free = np.setdiff1d(np.unique(model.dofs[stiffness > 0]), model.fixed)
    if np.any(force[np.setdiff1d(model.free, free)]):
        raise ValueError("lost a load attachment")
    u = np.zeros(model.size)
    u[free] = splu(matrix[free][:, free]).solve(force[free])
    residual = matrix @ u - force
    relative = np.linalg.norm(residual[free]) / np.linalg.norm(force)
    balance = abs(residual[model.fixed[model.fixed % 2 == 1]].sum() / 200e3 - 1)
    if not (relative < 1e-8 and balance < 1e-8):
        raise ValueError("independent equilibrium check failed")
    strain = np.einsum("qai,ci->cqa", model.b, u[model.dofs])
    stress = np.einsum("ab,cqb->cqa", model.d, strain) * modulus[:, None, None]
    vm, _ = von_mises(stress)
    if panel is not None:
        panel.extend((model.origins, stiffness, vm.max(axis=1)/1e6))
    return dict(peak_cell_xy=model.origins[np.argmax(vm.max(axis=1))].tolist(),
                compliance=float(force @ u), free_residual=float(relative),
                force_imbalance=float(balance), peak_pa=float(vm.max()),
                interior_peak_pa=float(vm[model.sample].max()))


def check(directory, n, panel=None):
    model = LBracket(n)
    field = read_field(directory, n)
    rho = np.array([field[tuple(origin)] for origin in model.origins])
    centers = read_rows(directory / "cell-centers.csv")
    mask = read_rows(directory / "solid-mask.csv")
    retained = {int(row["active_cell_index"]): int(row["retained"]) for row in mask}
    if (len(mask) != len(field) or len(retained) != len(field) or
            not set(retained.values()) <= {0, 1}):
        raise ValueError("invalid solid mask")
    solid = {(round(float(row["x_center"])*n-.5), round(float(row["y_center"])*n-.5)):
             retained[int(row["active_cell_index"])] for row in centers}
    binary = np.array([solid[tuple(origin)] for origin in model.origins])
    history = [{k: float(v) for k, v in row.items()}
               for row in read_rows(directory / "history.csv")]
    result = json.loads((directory / "optimization.json").read_text())
    if (not 1 <= result["iterations"] <= 500 or
            [row["iteration"] for row in history] != list(range(result["iterations"]+1)) or
            not all(math.isfinite(x) for row in history for x in row.values()) or
            result["stop_reason"] != "change_tolerance" or
            any(row["max_design_change"] <= .01 for row in history[1:-1]) or
            history[-1]["max_design_change"] > .01 or
            abs(rho.mean()-history[-1]["volume_fraction"]) > 1e-9 or
            max(abs(row["volume_fraction"]-.4) for row in history) > 1e-9 or
            max(row["relative_solve_residual"] for row in history) > 1e-8):
        raise ValueError(f"history check failed for {directory}")
    native = json.loads((directory / "solid-reanalysis.json").read_text())
    geometry = json.loads((directory / "realization.json").read_text())
    if (not geometry["validation"]["watertight"] or geometry["threshold"] != .5 or
            native["retained_cells"] != binary.sum() or
            native["stress_sample_count"] != 4*binary.sum() or
            native["relative_free_residual"] > 1e-8 or
            native["relative_vertical_force_imbalance"] > 1e-8):
        raise ValueError("solid replay failed")
    density = reference(model, 1e-9 + (1-1e-9)*rho**3)
    sharp = reference(model, binary, panel)
    gap = max(abs(density["compliance"]/history[-1]["compliance"]-1),
              abs(sharp["compliance"]/native["compliance"]-1),
              abs(sharp["peak_pa"]/native["maximum_sampled_von_mises_stress"]-1))
    if not gap < 1e-7:
        raise ValueError(f"Q1 discrepancy {gap}")
    return field, binary, dict(final=history[-1], density=density, solid=sharp,
        retained=int(binary.sum()), solid_fraction=float(binary.mean()),
        solid_within_budget=bool(binary.mean() <= .4), maximum_relative_gap=gap,
        maximum_volume_error=max(abs(row["volume_fraction"]-.4) for row in history),
        maximum_state_residual=max(row["relative_solve_residual"] for row in history))


def plot(panels, path):
    # Use a common, discrete MPa scale so that refinement is comparable.
    palette = ("#163553", "#13577a", "#177e89", "#36a38a", "#88bf75",
               "#d9d561", "#f9b550", "#f47a40", "#ce3a35", "#8c1f42")
    limits = (1, 2, 3, 4, 5, 6, 8, 12, 20)
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1050 486">',
           '<title>Maximum sampled von Mises stress in each retained cell, MPa</title>',
           '<rect width="1050" height="486" fill="#f9faf7"/>',
           '<g font-family="sans-serif" fill="#163553">',
           '<text x="29" y="34" font-size="22" font-weight="bold">Sharp L-brackets · cell peak von Mises stress (MPa)</text>']
    for index, (n, (origins, mask, peak)) in enumerate(panels.items()):
        x = 30+index*346
        svg.append(f'<text x="{x}" y="72" font-size="18">{n} × {n} · peak {peak.max():.2f} MPa</text>')
        svg.append(f'<g transform="translate({x},382) scale({294/n}, {-294/n})" shape-rendering="crispEdges">')
        svg.append(f'<path d="M0 0H{n}V{2*n//5}H{2*n//5}V{n}H0Z" fill="#e8eeec"/>')
        bins = np.searchsorted(limits, peak, side="right")
        for i, color in enumerate(palette):
            cells = origins[(bins == i) & (mask == 1)]
            commands = "".join(f"M{a} {b}h1v1h-1Z" for a, b in cells)
            svg.append(f'<path fill="{color}" d="{commands}"/>')
        a, b = origins[peak.argmax()] + .5
        svg.append(f'</g><circle cx="{x+294*a/n}" cy="{382-294*b/n}" r="8" fill="none" stroke="#171c29" stroke-width="1.7"/>')
    for i, color in enumerate(palette):
        svg.append(f'<rect x="{30+64*i}" y="408" width="64" height="14" fill="{color}"/>')
    for i, label in enumerate((0, *limits)):
        svg.append(f'<text x="{30+64*i}" y="444" font-size="15">{label}</text>')
    svg.append('<text x="700" y="421" font-size="16">○  Highest sample</text>')
    svg.append('<text x="700" y="444" font-size="16">Pale grey shows removed cells</text>')
    svg.append('<text x="30" y="472" font-size="15">Serial · threshold 0.5 with attachments · 200 kN downward load · highest color includes all values ≥20 MPa</text></g></svg>')
    path.write_text("\n".join(svg)+"\n")


def audit(root, figure=None):
    report = {"backend_comparison": {}}
    fields, panels = {}, {}
    for backend in ("serial", "cuda"):
        report[backend] = {}
        for n in (40, 80, 160):
            field, mask, row = check(root / backend / str(n), n,
                                     panels.setdefault(n, []) if backend == "serial" else None)
            report[backend][n] = row
            fields[backend, n] = field, mask
            if n > 40:
                row["restriction_to_previous_grid"] = compare(
                    fields[backend, n//2][0], field, n//2, n)
            if backend == "cuda":
                other, other_mask = fields["serial", n]
                report["backend_comparison"][n] = dict(
                    mask_disagreements=int(np.count_nonzero(mask != other_mask)),
                    maximum_density_difference=max(abs(field[k]-other[k]) for k in field),
                    relative_compliance_difference=abs(
                        row["final"]["compliance"]/report["serial"][n]["final"]["compliance"]-1))
    if figure:
        plot(panels, figure)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.root, args.figure), indent=2, allow_nan=False))
