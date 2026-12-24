#!/usr/bin/env python3
"""Select connected, attachment-preserving bridge masks under the volume budget."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation, label
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from bridge_solid_reference import (solve, _CORNERS, _element_stiffness,
                                   _unit_element_stiffness, trace_boundary_loops,
                                   DensityGrid3D, extract_voxel_surface,
                                   validate_closed_surface)


def valid_surface(data, mask):
    try:
        if data["dimension"] == 2:
            trace_boundary_loops(mask.tolist())
        else:
            nx, ny, nz = data["counts"]
            spacing = np.asarray(data["lengths"])/data["counts"]
            grid = DensityGrid3D(nx, ny, nz, (0., 0., 0.), tuple(spacing),
                                 tuple(data["lengths"]),
                                 tuple(tuple(tuple(float(v) for v in row) for row in plane)
                                       for plane in mask))
            validate_closed_surface(extract_voxel_surface(grid))
        return True
    except ValueError:
        return False


def attachment_mask(data):
    counts = tuple(data["counts"][::-1])
    spacing = np.asarray(data["lengths"])/data["counts"]
    strip = round(data["support_width"]/spacing[0])
    deck = round(data["deck_thickness"]/spacing[-1])
    anchors = np.zeros(counts, dtype=bool)
    anchors[-deck:] = True
    anchors[0, ..., :strip] = True
    anchors[0, ..., -strip:] = True
    return anchors


def cell_energies(data, mask, *, with_compliance=False):
    """Unit-material strain energies from an ersatz solve for swap ranking."""
    counts = np.asarray(data["counts"])
    dim = len(counts)
    spacing = np.asarray(data["lengths"])/counts
    cells = np.indices(tuple(counts[::-1])).reshape(dim, -1).T[:, ::-1]
    corners = (np.array([[0, 0], [1, 0], [1, 1], [0, 1]]) if dim == 2 else _CORNERS)
    nodes = cells[:, None, :] + corners
    ids = np.ravel_multi_index(tuple(nodes[:, :, d] for d in reversed(range(dim))),
                               tuple((counts+1)[::-1]))
    dofs = (dim*ids[:, :, None]+np.arange(dim)).reshape(len(cells), -1)
    size = dim*int(np.prod(counts+1))
    ke = (_unit_element_stiffness(*spacing, data["poisson_ratio"]) if dim == 2 else
          _element_stiffness(*spacing, data["poisson_ratio"]))
    floor = data["minimum_modulus"]
    modulus = floor+(1-floor)*mask.ravel()
    rows = np.repeat(dofs, dofs.shape[1], axis=1).ravel()
    cols = np.tile(dofs, (1, dofs.shape[1])).ravel()
    matrix = coo_matrix(((modulus[:, None, None]*ke).ravel(), (rows, cols)),
                        shape=(size, size)).tocsr()
    grid = np.indices(tuple((counts+1)[::-1])).reshape(dim, -1).T[:, ::-1]
    xyz = grid*spacing
    fixed_nodes = np.flatnonzero((grid[:, -1] == 0) &
        ((xyz[:, 0] <= data["support_width"]+1e-12) |
         (xyz[:, 0] >= data["lengths"][0]-data["support_width"]-1e-12)))
    fixed = (dim*fixed_nodes[:, None]+np.arange(dim)).ravel()
    free = np.setdiff1d(np.arange(size), fixed)
    top = np.flatnonzero(cells[:, -1] == counts[-1]-1)
    top_nodes = ids[top][:, corners[:, -1] == 1]
    rhs = np.zeros(size)
    np.add.at(rhs, (dim*top_nodes+dim-1).ravel(), -1/(top_nodes.size))
    u = np.zeros(size)
    u[free] = spsolve(matrix[free][:, free], rhs[free])
    energy = np.einsum("bi,ij,bj->b", u[dofs], ke, u[dofs]).reshape(mask.shape)
    return (energy, float(rhs @ u)) if with_compliance else energy


def repair(data):
    counts = tuple(data["counts"][::-1])
    dim = data["dimension"]
    if dim not in (2, 3) or len(counts) != dim or math.prod(counts) > 10000:
        raise ValueError("bridge repair requires a bounded 2D or 3D field")
    rho = np.asarray(data["density"], dtype=float).reshape(counts)
    if not np.all(np.isfinite(rho)) or np.any((rho < 0) | (rho > 1)):
        raise ValueError("density outside [0, 1]")
    spacing = np.asarray(data["lengths"])/data["counts"]
    strip = round(data["support_width"]/spacing[0])
    deck = round(data["deck_thickness"]/spacing[-1])
    if (strip < 1 or deck < 1 or
            not np.isclose(strip*spacing[0], data["support_width"]) or
            not np.isclose(deck*spacing[-1], data["deck_thickness"])):
        raise ValueError("attachments must align with cells")
    anchors = attachment_mask(data)
    # Budget includes the passive deck. Round down to a whole cell.
    budget = math.floor((deck/counts[0] +
        (1-deck/counts[0])*data["volume_target"])*rho.size + 1e-9)
    if not int(anchors.sum()) <= budget <= rho.size:
        raise ValueError("infeasible attachment or volume budget")
    mask = (rho >= .4) | anchors
    labels, _ = label(mask)
    anchor_labels = np.unique(labels[anchors])
    if len(anchor_labels) != 1 or anchor_labels[0] == 0:
        raise ValueError("initial threshold does not connect all attachments")
    mask = labels == anchor_labels[0]
    added = removed = 0
    while int(mask.sum()) < budget:
        candidates = np.flatnonzero(binary_dilation(mask) & ~mask)
        if not len(candidates):
            raise ValueError("no adjacent cells available")
        index = candidates[np.argmax(rho.flat[candidates])]
        mask.flat[index] = True
        added += 1
    while int(mask.sum()) > budget:
        candidates = np.flatnonzero(mask & ~anchors)
        energy = cell_energies(data, mask)
        candidates = candidates[np.argsort(energy.flat[candidates], kind="stable")]
        batch = min(8, int(mask.sum())-budget)
        for _ in range(len(candidates)):
            trial = mask.copy()
            trial.flat[candidates[:batch]] = False
            if label(trial)[1] == 1 and valid_surface(data, trial):
                mask = trial
                removed += batch
                break
            if batch > 1:
                batch = max(1, batch//2)
            else:
                candidates = np.roll(candidates, -1)
        else:
            raise ValueError("cannot remove cells without disconnecting the bridge")
    if not np.all(mask[anchors]) or int(mask.sum()) != budget or label(mask)[1] != 1:
        raise AssertionError("repair invariant failed")
    return mask, dict(budget_cells=budget, added_cells=added, removed_cells=removed,
                      retained_cells=int(mask.sum()), volume_fraction=float(mask.mean()))


def evaluate(data, swap_steps=12):
    if not 0 <= swap_steps <= 100:
        raise ValueError("swap limit must be between 0 and 100")
    mask, report = repair(data)
    def analyze(candidate):
        solid = dict(data, density=candidate.astype(float).ravel().tolist())
        return solve(solid, .5)

    result = analyze(mask)
    if result["status"] != "pass" or result["surface_status"] != "valid":
        raise ValueError(f"repaired geometry failed: {result}")
    initial_compliance = result["compliance"]
    history = [initial_compliance]
    anchors = attachment_mask(data)
    for _ in range(swap_steps):
        energy = cell_energies(data, mask)
        additions = np.flatnonzero(binary_dilation(mask) & ~mask)
        removals = np.flatnonzero(mask & ~anchors)
        additions = additions[np.argsort(-energy.flat[additions], kind="stable")[:12]]
        removals = removals[np.argsort(energy.flat[removals], kind="stable")[:12]]
        best, best_result = None, result
        proposals = [(additions[:k], removals[:k]) for k in (8, 4, 2)]
        proposals.extend(([add], [remove]) for add in additions[:4] for remove in removals[:4])
        for add, remove in proposals:
            if len(add) != len(remove):
                continue
            candidate = mask.copy()
            candidate.flat[add], candidate.flat[remove] = True, False
            if label(candidate)[1] != 1:
                continue
            try:
                trial = analyze(candidate)
            except ArithmeticError:
                continue
            if (trial["status"] == "pass" and trial["surface_status"] == "valid" and
                    trial["compliance"] < best_result["compliance"]*(1-1e-10)):
                best, best_result = candidate, trial
        if best is None:
            break
        mask, result = best, best_result
        history.append(result["compliance"])
    if result["retained_cells"] != report["budget_cells"]:
        raise ValueError("solid reanalysis changed the selected mask")
    report.update(initial_compliance=initial_compliance, swap_history=history,
                  accepted_swaps=len(history)-1, swap_limit=swap_steps)
    return dict(counts=data["counts"], selection=report, solid=result,
                mask=mask.astype(int).ravel().tolist())


def verify(data, record):
    """Reassemble the sharp solid from the saved mask and check its budget."""
    counts = tuple(data["counts"][::-1])
    values = np.asarray(record["mask"])
    if values.size != math.prod(counts) or not np.all((values == 0) | (values == 1)):
        raise ValueError("invalid saved mask")
    mask = values.reshape(counts).astype(bool)
    anchors = attachment_mask(data)
    deck = round(data["deck_thickness"]/(data["lengths"][-1]/data["counts"][-1]))
    fraction = deck/counts[0]+(1-deck/counts[0])*data["volume_target"]
    budget = math.floor(fraction*mask.size+1e-9)
    if (not np.all(mask[anchors]) or label(mask)[1] != 1 or
            int(mask.sum()) != budget or not valid_surface(data, mask)):
        raise ValueError("saved mask violates attachment, connectivity, surface or volume")
    actual = solve(dict(data, density=values.astype(float).tolist()), .5)
    if actual["status"] != "pass" or actual["surface_status"] != "valid":
        raise ValueError("saved solid failed reanalysis")
    for key, value in actual.items():
        saved = record["solid"][key]
        if isinstance(value, (float, int)):
            if not math.isclose(value, saved, rel_tol=1e-9, abs_tol=1e-10):
                raise ValueError(f"solid reanalysis mismatch for {key}")
        elif value != saved:
            raise ValueError(f"solid metadata mismatch for {key}")
    history = record["selection"]["swap_history"]
    if (not history or history[-1] != record["solid"]["compliance"] or
            any(b >= a for a, b in zip(history, history[1:]))):
        raise ValueError("invalid compliance history")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fields", nargs="+", type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--verify", action="store_true", help="reanalyze the saved output masks")
    args = p.parse_args()
    if args.verify:
        records = json.loads(args.output.read_text())
        for path in args.fields:
            verify(json.loads(path.read_text()), records[path.stem])
        print(f"Verified {len(args.fields)} saved solid masks")
        return
    results = {path.stem: evaluate(json.loads(path.read_text())) for path in args.fields}
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    for name, result in results.items():
        print(name, result["selection"]["volume_fraction"], result["solid"]["compliance"])


if __name__ == "__main__":
    main()
