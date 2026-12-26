"""Local source-bracket constraints and selected adjoint derivatives."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from l_bracket_stress_reference import von_mises
from rutsch_refined_state import factor_state, refine


def linearize(pilot, x, tolerance=.01, stress_only=False):
    m = pilot.model
    t = np.tanh(5*(pilot.filter @ x+pilot.filter_offset-.5))
    rho = 1e-9+(1.-1e-9)*(np.tanh(2.5)+t)/(2*np.tanh(2.5))
    dr = (1.-1e-9)*5*(1-t*t)/(2*np.tanh(2.5))
    refined = getattr(pilot, "refined_state", False)
    if refined:
        matrix, factor = factor_state(pilot, rho)
        u = np.zeros(m.size, dtype=np.longdouble)
        u[m.free] = refine(matrix, factor, m.force[m.free])
    else:
        matrix = coo_matrix(((pilot.young*rho[:, None, None]**3*pilot.unit).ravel(),
                             (m.rows, m.cols)), shape=(m.size,)*2).tocsc()
        factor = splu(matrix[m.free][:, m.free])
        u = np.zeros(m.size)
        u[m.free] = factor.solve(m.force[m.free])
    stress = np.einsum("ab,bi,ci->ca", pilot.constitutive, pilot.center, u[m.dofs])
    vm, dvm = von_mises(stress)
    den = .2+.8*rho
    relax = rho/den
    stress_ids = np.flatnonzero(pilot.stress_cells)
    gs = (relax*vm/pilot.stress_limit-1.)[stress_ids]
    gd = -u[pilot.nodes]/pilot.displacement_limit-1.
    # Every constraint is checked for feasibility. Limit only the adjoint
    # columns in the trial subproblem, prioritizing the largest residuals.
    all_g = gs if stress_only else np.r_[gs, gd]
    candidates = np.flatnonzero(all_g >= -tolerance)
    limit = 64 if refined else 128
    if len(candidates) > limit:
        candidates = candidates[np.argsort(all_g[candidates])[-limit:]]
    si = stress_ids[candidates[candidates < pilot.nstress]]
    di = pilot.nodes[candidates[candidates >= pilot.nstress]-pilot.nstress]
    count = len(si)+len(di)
    rhs = np.zeros((m.size, count))
    for j, cell in enumerate(si):
        local = (relax[cell]/pilot.stress_limit)*(dvm[cell] @ pilot.constitutive @ pilot.center)
        np.add.at(rhs[:, j], m.dofs[cell], local)
    for j, node in enumerate(di, len(si)):
        rhs[node, j] = -1./pilot.displacement_limit
    adj = np.zeros(rhs.shape, dtype=np.longdouble if refined else float)
    if count:
        adj[m.free] = (refine(matrix, factor, rhs[m.free], transpose=True) if refined
                       else factor.solve(rhs[m.free], trans="T"))
    physical = np.empty((pilot.ns, count))
    for j in range(count):
        contraction = np.einsum("ci,ij,cj->c", adj[m.dofs, j], pilot.unit, u[m.dofs])
        physical[:, j] = -3*pilot.young*rho**2*contraction
        if j < len(si):
            cell = si[j]
            physical[cell, j] += .2/den[cell]**2*vm[cell]/pilot.stress_limit
    jac = np.asarray(pilot.filter.T @ (dr[:, None]*physical), dtype=float).T
    objective = np.asarray(pilot.filter.T @ (dr/pilot.ns))
    selected = np.r_[relax[si]*vm[si]/pilot.stress_limit-1., -u[di]/pilot.displacement_limit-1.]
    metrics = dict(volume=float(rho.mean()), stress_utilization=float(gs.max()+1),
                   displacement_utilization=float(gd.max()+1),
                   maximum_violation=float(max(0., all_g.max())))
    return objective, jac, np.asarray(selected, dtype=float), metrics
