#!/usr/bin/env python3
"""Reassemble the final source-inspired pilot field and check its metrics."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import convolve
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from l_bracket_stress_reference import LBracket, element_operators, von_mises
from rutsch_refined_state import refine


def check(path):
    return check_data(json.loads(path.read_text()))


def check_data(result):
    n = result["grid"][0] if isinstance(result["grid"], list) else result["grid"]
    if n not in (20, 40, 80, 160, 200):
        raise ValueError("audit limited to pilot grids")
    model = LBracket(n)
    x = np.asarray(result["design"])
    if x.shape != (len(model.dofs),) or np.any(~np.isfinite(x)) or np.any(x < 1e-9-1e-12) or np.any(x > 1.+1e-12):
        raise ValueError("invalid design")
    padding = result.get("padding", "active")
    if padding not in ("active", "zero_exterior", "boundary_solid"):
        raise ValueError("unsupported padding")
    centers = (model.origins+.5)/n
    tree = cKDTree(centers)
    distances = tree.sparse_distance_matrix(tree, .015, output_type="coo_matrix")
    weights = np.maximum(0., .015-distances.data)
    matrix_filter = coo_matrix((weights, (distances.row, distances.col)),
                               shape=(len(x), len(x))).tocsr()
    denominator = np.asarray(matrix_filter.sum(axis=1)).ravel()
    if padding in ("zero_exterior", "boundary_solid"):
        reach = int(np.ceil(.015*n))
        denominator[:] = sum(max(0., .015-np.hypot(i/n, j/n))
                             for i in range(-reach, reach+1) for j in range(-reach, reach+1))
    filtered = (matrix_filter @ x)/denominator
    if padding == "boundary_solid":
        # Independent raster convolution of the prescribed exterior field.
        reach = int(np.ceil(.015*n))
        iy, ix = np.mgrid[-reach:n+reach, -reach:n+reach]
        px, py = (ix+.5)/n, (iy+.5)/n
        support_distance = np.hypot(px-np.clip(px, 0., .4), py-1.)
        load_distance = np.hypot(px-np.clip(px, .95, 1.), py-.4)
        exterior = np.ones(ix.shape, dtype=bool)
        origins = np.asarray(model.origins, dtype=int)
        exterior[origins[:, 1]+reach, origins[:, 0]+reach] = False
        solid = exterior & (np.minimum(support_distance, load_distance) <= .015)
        ky, kx = np.mgrid[-reach:reach+1, -reach:reach+1]
        kernel = np.maximum(0., .015-np.hypot(kx/n, ky/n))
        contribution = convolve(solid.astype(float), kernel/kernel.sum(), mode="constant")
        filtered += contribution[origins[:, 1]+reach, origins[:, 0]+reach]
    beta = result["history"][-1]["beta"]
    rho = (np.tanh(beta/2)+np.tanh(beta*(filtered-.5)))/(2*np.tanh(beta/2))
    if result.get("projection") != "source_inverse":
        rho = 1e-9+(1.-1e-9)*rho
    _, _, b, d, stiffness = element_operators((1/n, 1/n), .3)
    floor = result.get("stiffness_floor", 0.)
    modulus = np.longdouble(1e5)*(floor+(1.-floor)*rho.astype(np.longdouble)**3)
    matrix = coo_matrix(((modulus[:, None, None]*stiffness.astype(np.longdouble)).ravel(),
                         (model.rows, model.cols)), shape=(model.size,)*2).tocsr()
    free_matrix = matrix[model.free][:, model.free].tocsc()
    factor = splu(free_matrix.astype(float))
    u = np.zeros(model.size, dtype=np.longdouble)
    u[model.free] = refine(free_matrix, factor, model.force[model.free])
    center = (model.origins+.5)/n
    # Explicit segment distances also handle the re-entrant corner.
    polygon = np.array([(0., 0.), (1., 0.), (1., .4), (.4, .4), (.4, 1.), (0., 1.)])
    distances = []
    for a, bnd in zip(polygon, np.roll(polygon, -1, axis=0), strict=True):
        edge = bnd-a
        t = np.clip(np.sum((center-a)*edge, axis=1)/np.dot(edge, edge), 0., 1.)
        distances.append(np.sqrt(np.sum((center-a-t[:, None]*edge)**2, axis=1)))
    selected = np.min(distances, axis=0) >= .015
    exclusion = result.get("stress_exclusion", "edge_band")
    if exclusion == "load_square_0.2":
        selected &= ~((center[:, 0] >= .8) & (center[:, 1] >= .2) & (center[:, 1] <= .4))
    elif exclusion != "edge_band":
        raise ValueError("unsupported stress exclusion")
    base = np.einsum("ab,bi,ci->ca", 1e5*d, b.mean(axis=0), u[model.dofs])
    vm, _ = von_mises(base)
    stress = (rho/(.2+.8*rho)*vm)[selected].max()/result.get("stress_limit", 70.)
    nodes = np.setdiff1d(np.arange(1, model.size, 2), model.fixed)
    displacement = (-u[nodes]).max()/result.get("displacement_limit", .003)
    metrics = dict(volume=float(rho.mean()), stress_utilization=float(stress),
                   displacement_utilization=float(displacement))
    gap = max(abs(v-result[k])/max(1., abs(v)) for k, v in metrics.items())
    residual = np.linalg.norm((matrix @ u-model.force)[model.free])/np.linalg.norm(model.force[model.free])
    if gap > 1e-7 or residual > 1e-8:
        raise ValueError(f"reassembly mismatch {gap}, residual {residual}")
    families = result.get("constrained_families", ["stress", "displacement"])
    if families not in (["stress"], ["stress", "displacement"]):
        raise ValueError("unsupported constraint families")
    constrained_max = stress if families == ["stress"] else max(stress, displacement)
    return dict(grid=n, **metrics, maximum_relative_gap=float(gap),
                relative_state_residual=float(residual),
                feasible_to_1e_3=bool(max(stress, displacement) <= 1.001),
                constrained_families=families, constrained_feasible_to_1e_3=bool(constrained_max <= 1.001))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.result), indent=2))
