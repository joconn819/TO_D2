#!/usr/bin/env python3
"""Validate overlapping local Q1 corrections against nested energy errors."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.stats import spearmanr


def operators(dim, spacing, elastic):
    corners = np.array(list(product((0, 1), repeat=dim)))[:, ::-1]
    components = dim if elastic else 1
    n = len(corners)*components
    ke = np.zeros((n, n))
    nu = .3
    mu, lam = 1/(2*(1+nu)), nu/((1+nu)*(1-2*nu))
    if dim == 2:
        constitutive = np.array([[lam+2*mu, lam, 0], [lam, lam+2*mu, 0], [0, 0, mu]])
    else:
        constitutive = np.zeros((6, 6))
        constitutive[:3, :3] = lam
        np.fill_diagonal(constitutive[:3, :3], lam+2*mu)
        constitutive[3:, 3:] = np.eye(3)*mu

    def gradients(point):
        g = np.empty((len(corners), dim))
        for i, corner in enumerate(corners):
            for d in range(dim):
                g[i, d] = (2*corner[d]-1)/spacing[d]
                for a in range(dim):
                    if a != d:
                        g[i, d] *= point[a] if corner[a] else 1-point[a]
        return g

    for point in product((.5-.5/np.sqrt(3), .5+.5/np.sqrt(3)), repeat=dim):
        g = gradients(point)
        if elastic:
            b = np.zeros((3 if dim == 2 else 6, n))
            for i, grad in enumerate(g):
                for a in range(dim):
                    b[a, dim*i+a] = grad[a]
                pairs = [(0, 1)] if dim == 2 else [(0, 1), (1, 2), (0, 2)]
                for row, (a, c) in enumerate(pairs, dim):
                    b[row, dim*i+a] = grad[c]
                    b[row, dim*i+c] = grad[a]
            local = b.T @ constitutive @ b
        else:
            local = g @ g.T
        ke += local*np.prod(spacing)/(2**dim)
    return corners, ke, gradients, constitutive


def assemble(coef, elastic, lengths=None, load=None):
    dim = coef.ndim
    counts = np.array(coef.shape[::-1])
    spacing = np.asarray(lengths if lengths is not None else np.ones(dim))/counts
    corners, ke, gradients, constitutive = operators(dim, spacing, elastic)
    comp = dim if elastic else 1
    cells = np.indices(coef.shape).reshape(dim, -1).T[:, ::-1]
    nodes = cells[:, None, :] + corners
    ids = np.ravel_multi_index(tuple(nodes[:, :, d] for d in reversed(range(dim))),
                               tuple((counts+1)[::-1]))
    dofs = (comp*ids[:, :, None]+np.arange(comp)).reshape(len(cells), -1)
    n = dofs.shape[1]
    size = comp*int(np.prod(counts+1))
    matrix = coo_matrix(((coef.ravel()[:, None, None]*ke).ravel(),
                         (np.repeat(dofs, n, axis=1).ravel(),
                          np.tile(dofs, (1, n)).ravel())), shape=(size, size)).tocsr()
    rhs = np.zeros(size)
    if elastic:
        selected = np.flatnonzero(cells[:, 0] == counts[0]-1)
        face = ids[selected][:, corners[:, 0] == 1]
        np.add.at(rhs, (comp*face+1).ravel(),
                  (-1. if load is None else load)*np.prod(spacing[1:])/(2**(dim-1)))
    else:
        np.add.at(rhs, ids.ravel(), (1. if load is None else load)*np.prod(spacing)/(2**dim))
    node_shape = tuple((counts+1)[::-1])
    node_ids = np.arange(size).reshape(node_shape+(comp,))
    fixed = node_ids[(slice(None),)*(dim-1)+(0, slice(None))].ravel()
    free = np.setdiff1d(np.arange(size), fixed)
    u = np.zeros(size)
    u[free] = spsolve(matrix[free][:, free], rhs[free])
    return dict(matrix=matrix, rhs=rhs, u=u, dofs=dofs, ke=ke, corners=corners,
                gradients=gradients, constitutive=constitutive, comp=comp,
                node_ids=node_ids, spacing=spacing)


def assess(coef, elastic, lengths=None, load=None, return_scores=False):
    dim = coef.ndim
    if not np.all(np.isfinite(coef)) or np.min(coef) <= 0:
        raise ValueError("positive finite coefficients required for energy bounds")
    coarse = assemble(coef, elastic, lengths, load)
    fine_coef = coef
    for d in range(dim):
        fine_coef = fine_coef.repeat(2, axis=d)
    fine = assemble(fine_coef, elastic, lengths, load)
    from scipy.interpolate import RegularGridInterpolator
    axes = [np.linspace(0, 1, n+1) for n in coef.shape]
    interp = RegularGridInterpolator(axes, coarse["u"].reshape(coarse["node_ids"].shape))
    locations = np.stack(np.meshgrid(*[np.linspace(0, 1, 2*n+1) for n in coef.shape],
                                    indexing="ij"), axis=-1)
    prolong = interp(locations).ravel()
    error = fine["u"]-prolong
    comp = fine["comp"]
    fine_energy = fine_coef.ravel()*np.einsum("bi,ij,bj->b", error[fine["dofs"]],
                                              fine["ke"], error[fine["dofs"]])
    energy = fine_energy.reshape(tuple(v for n in coef.shape for v in (n, 2)))
    energy = energy.sum(axis=tuple(range(1, 2*dim, 2)))
    total = float(energy.sum())
    difference = float(fine["rhs"] @ fine["u"] - coarse["rhs"] @ coarse["u"])
    if not np.isclose(total, difference, rtol=1e-7, atol=1e-10):
        raise ValueError("nested energy identity failed")
    residual = fine["rhs"]-fine["matrix"] @ prolong
    # Coefficient ordering gives c_min A0 <= A <= c_max A0 on free DoFs.
    # Inverting reverses the ordering, giving bounds on r^T A^-1 r.
    unit = assemble(np.ones_like(fine_coef), elastic, lengths, load)
    fixed = unit["node_ids"][(slice(None),)*(dim-1)+(0, slice(None))].ravel()
    free = np.setdiff1d(np.arange(len(residual)), fixed)
    rfree = residual[free]
    unit_dual = float(rfree @ spsolve(unit["matrix"][free][:, free], rfree))
    lower, upper = unit_dual/float(coef.max()), unit_dual/float(coef.min())
    if not lower-1e-9*max(1., total) <= total <= upper+1e-9*max(1., total):
        raise ValueError("coefficient energy bounds failed")
    node_ids = fine["node_ids"]
    indicator = np.zeros(coef.shape)
    centered = np.zeros(coef.shape)
    for cell in np.ndindex(coef.shape):
        # One coarse-cell halo. Interior patch boundaries have zero correction.
        slices = []
        for i, n in zip(cell, coef.shape):
            lo, hi = max(0, 2*(i-1)), min(2*n, 2*(i+2))
            slices.append(slice(lo+(lo > 0), hi+1-(hi < 2*n)))
        ids = node_ids[tuple(slices)+(slice(None),)].ravel()
        # The x-min face is prescribed even when it lies on the patch boundary.
        mask = np.ones(node_ids.shape, dtype=bool)
        mask[(slice(None),)*(dim-1)+(0, slice(None))] = False
        ids = ids[mask.ravel()[ids]]
        r = residual[ids]
        correction = spsolve(fine["matrix"][ids][:, ids], r)
        indicator[cell] = max(0., float(r @ correction))
        local = np.zeros_like(residual)
        local[ids] = correction
        children = [np.ravel_multi_index(tuple(2*i+b for i, b in zip(cell, bits)), fine_coef.shape)
                    for bits in product((0, 1), repeat=dim)]
        v = local[fine["dofs"][children]]
        centered[cell] = float(np.sum(fine_coef.ravel()[children] *
            np.einsum("bi,ij,bj->b", v, fine["ke"], v)))
    # Each patch correction lies in the fine space, so its energy cannot
    # exceed the global fine-space error. Overlapping patches cannot be summed
    # into a lower bound without accounting for their overlap.
    if indicator.max() > total*(1+1e-7)+1e-10:
        raise ValueError("local correction exceeds global energy error")
    # At most 3**dim one-cell-halo patches cover any fine element.
    # The local corrections are energy projections of the global error.
    overlap = 3**dim
    if indicator.sum() > overlap*total*(1+1e-7)+1e-10:
        raise ValueError("overlapping corrections exceed the overlap bound")
    if centered.sum() > indicator.sum()*(1+1e-7)+1e-10:
        raise ValueError("centered energy exceeds whole-patch energy")
    # Center-flux jump baseline with coefficient weighting.
    field = coarse["u"][coarse["dofs"]].reshape((-1, len(coarse["corners"]), comp))
    grad = np.stack([field[i].T @ coarse["gradients"]([.5]*dim)
                     for i in range(len(field))]).reshape(coef.shape+(comp, dim))
    if elastic:
        strain = (grad+np.swapaxes(grad, -1, -2))/2
        mu, lam = 1/2.6, .3/(1.3*.4)
        flux = coef[..., None, None]*(2*mu*strain +
            lam*np.trace(strain, axis1=-2, axis2=-1)[..., None, None]*np.eye(dim))
    else:
        flux = coef[..., None, None]*grad
    jump = np.zeros(coef.shape)
    h = np.linalg.norm(coarse["spacing"])
    for axis in range(dim):
        physical_axis = dim-1-axis
        a = [slice(None)]*dim
        b = [slice(None)]*dim
        a[axis], b[axis] = slice(None, -1), slice(1, None)
        a, b = tuple(a), tuple(b)
        diff = flux[b][..., physical_axis]-flux[a][..., physical_axis]
        weight = 2/(coef[a]+coef[b])
        face = np.prod(coarse["spacing"])/coarse["spacing"][physical_axis]
        term = .5*h*face*weight*np.sum(diff**2, axis=-1)
        jump[a] += term
        jump[b] += term
    def score(values):
        divisor = 2**dim
        chosen = np.argsort(-values.ravel(), kind="stable")[:max(1, (coef.size+divisor-1)//divisor)]
        return dict(correlation=float(spearmanr(values.ravel(), energy.ravel()).statistic),
                    captured=float(energy.ravel()[chosen].sum()/total))
    result = dict(coarse_compliance=float(coarse["rhs"] @ coarse["u"]),
                energy_error_squared=total, maximum_patch_effectivity=float(indicator.max()/total),
                overlapping_sum_effectivity=float(indicator.sum()/total),
                overlap_multiplicity=overlap,
                certified_nested_lower_bound=float(indicator.sum()/overlap),
                centered_nested_lower_bound=float(centered.sum()/overlap),
                coefficient_nested_lower_bound=lower, coefficient_nested_upper_bound=upper,
                patch=score(indicator), centered_patch=score(centered), jump=score(jump))
    return (result, centered) if return_scores else result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    rng = np.random.default_rng(20261224)
    results = {}
    for dim in (2, 3):
        shape = (8,)*dim if dim == 2 else (6,)*dim
        coords = np.indices(shape, dtype=float)/np.array(shape).reshape((-1,)+(1,)*dim)
        x, y = coords[-1], coords[-2]
        fields = dict(gradient=.2+.6*x, inclusion=np.where((x-.7)**2+(y-.5)**2 < .12, .12, .75),
                      stripes=np.where(np.sin(10*x+5*y)>0, .18, .82),
                      random=rng.uniform(.15, .85, shape))
        for physics in ("heat", "elasticity"):
            for name, rho in fields.items():
                coef = .001+.999*rho**3
                results[f"{physics}_{dim}d_{name}"] = assess(coef, physics == "elasticity")
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    print(f"Checked {len(results)} nested-energy fields")


if __name__ == "__main__":
    main()
