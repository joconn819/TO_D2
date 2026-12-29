#!/usr/bin/env python3
"""Audit local stress and displacement KKT conditions on a source-grid field."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

from l_bracket_stress_reference import von_mises
from rutsch_volume_al_pilot import Pilot
from rutsch_refined_state import factor_state, refine


def fit_maximum(x, lower, objective, scaled_jac, scaled_g, initial):
    """Minimize the maximum projected stationarity/complementarity residual."""
    def error(z):
        lag = objective+scaled_jac @ z
        return max(float(np.max(abs(np.clip(lag, x-1., x-lower)))),
                   float(np.max(abs(z*scaled_g))))

    low, high, z = 0., error(initial), initial.copy()
    for _ in range(24):
        t = (low+high)/2
        upper = x-lower > t
        lower_rows = 1.-x > t
        a = np.vstack((scaled_jac[upper], -scaled_jac[lower_rows]))
        b = np.r_[t-objective[upper], t+objective[lower_rows]]
        limits = t/np.maximum(abs(scaled_g), 1e-30)
        candidate = linprog(np.zeros(len(z)), A_ub=a, b_ub=b,
                            bounds=list(zip(np.zeros(len(z)), limits)),
                            method="highs", options={
                                "primal_feasibility_tolerance": 1e-9,
                                "dual_feasibility_tolerance": 1e-9})
        if candidate.success and error(candidate.x) <= t+2e-9:
            high, z = t, candidate.x
        else:
            low = t
    return z


def run(path, active_tolerance=1e-3, fit_norm="least_squares"):
    data = json.loads(path.read_text())
    if (data["grid"] != [200, 200] or data["stiffness_floor"] != 0. or
            data["history"][-1]["beta"] != 5.):
        raise ValueError("requires an exact-stiffness 200-grid beta-5 field")
    pilot = Pilot(200, 0., data["padding"], data.get("stress_limit", 70.),
                  data.get("displacement_limit", .003))
    source_inverse = data.get("projection") == "source_inverse"
    lower = 1e-9
    if source_inverse:
        from rutsch_source_projection_sdm import SourceProjectionPilot, design_minimum
        pilot = SourceProjectionPilot(200)
        lower = design_minimum(5.)
    exclusion = data.get("stress_exclusion", "edge_band")
    if exclusion == "load_square_0.2":
        centers = (pilot.model.origins+.5)/200
        pilot.stress_cells &= ~((centers[:, 0] >= .8) & (centers[:, 1] >= .2) &
                               (centers[:, 1] <= .4))
        pilot.nstress = int(pilot.stress_cells.sum())
    elif exclusion != "edge_band":
        raise ValueError("unsupported stress exclusion")
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (pilot.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid design")
    m = pilot.model
    t = np.tanh(5*(pilot.filter @ x+pilot.filter_offset-.5))
    factor_min = 1. if source_inverse else 1.-1e-9
    rho = (1.-factor_min)+factor_min*(np.tanh(2.5)+t)/(2*np.tanh(2.5))
    dr = factor_min*5*(1-t*t)/(2*np.tanh(2.5))
    matrix, factor = factor_state(pilot, rho)
    u = np.zeros(m.size, dtype=np.longdouble)
    u[m.free] = refine(matrix, factor, m.force[m.free])
    stress = np.einsum("ab,bi,ci->ca", pilot.constitutive, pilot.center, u[m.dofs])
    vm, dvm = von_mises(stress)
    den = .2+.8*rho
    relax = rho/den
    stress_ids = np.flatnonzero(pilot.stress_cells)
    gs = (relax*vm/pilot.stress_limit-1.)[stress_ids]
    gd = -u[pilot.nodes]/pilot.displacement_limit-1.
    si = stress_ids[gs >= -active_tolerance]
    di = pilot.nodes[gd >= -active_tolerance] if "displacement" in data.get(
        "constrained_families", ["stress", "displacement"]) else np.array([], dtype=int)
    count = len(si)+len(di)
    if count > 128:
        raise ValueError(f"{count} active candidates exceed the 128-column audit budget")
    rhs = np.zeros((m.size, count))
    for j, cell in enumerate(si):
        local = (relax[cell]/pilot.stress_limit) * (dvm[cell] @ pilot.constitutive @ pilot.center)
        np.add.at(rhs[:, j], m.dofs[cell], local)
    for j, node in enumerate(di, len(si)):
        rhs[node, j] = -1./pilot.displacement_limit
    adj = np.zeros(rhs.shape, dtype=np.longdouble)
    if count:
        adj[m.free] = refine(matrix, factor, rhs[m.free], transpose=True)
    physical = np.empty((pilot.ns, count))
    for j in range(count):
        contraction = np.einsum("ci,ij,cj->c", adj[m.dofs, j], pilot.unit, u[m.dofs])
        physical[:, j] = -3*pilot.young*rho**2*contraction
        if j < len(si):
            cell = si[j]
            physical[cell, j] += .2/den[cell]**2*vm[cell]/pilot.stress_limit
    jac = np.asarray(pilot.filter.T @ (dr[:, None]*physical), dtype=float)
    objective = np.asarray(pilot.filter.T @ (dr/pilot.ns))
    scale = max(float(np.max(abs(objective))), 1e-30)
    objective /= scale
    g = np.r_[relax[si]*vm[si]/pilot.stress_limit-1., -u[di]/pilot.displacement_limit-1.]
    column_scale = np.maximum(np.linalg.norm(jac, axis=0), 1e-30)
    scaled_jac = jac/column_scale
    scaled_g = g/column_scale
    def residual(z):
        lag = objective+scaled_jac @ z
        return np.r_[x-np.clip(x-lag, lower, 1.), z*scaled_g]
    def merit(z):
        lag = objective+scaled_jac @ z
        interior = (x-lag > lower) & (x-lag < 1.)
        r = residual(z)
        return .5*float(r @ r), scaled_jac.T @ (interior*r[:pilot.ns])+scaled_g*r[pilot.ns:]
    if count:
        fit = minimize(merit, np.full(count, .01), jac=True, method="L-BFGS-B",
                       bounds=[(0., None)]*count,
                       options=dict(maxiter=5000, maxls=50, ftol=1e-15, gtol=1e-10))
        if not np.all(np.isfinite(fit.x)):
            raise ValueError(f"nonfinite multiplier fit: {fit.message}")
        z = fit.x
        if fit_norm == "maximum":
            z = fit_maximum(x, lower, objective, scaled_jac, scaled_g, z)
    else:
        z = np.empty(0)
    lam = z/column_scale
    r = residual(z)
    # Verify selected local derivatives against independent centered differences.
    direction = np.sin(.4*np.arange(pilot.ns)) * ((x > 1e-4) & (x < 1.-1e-4))
    def refined_constraints(y):
        filtered = pilot.filter @ y + pilot.filter_offset
        t = np.tanh(5*(filtered-.5))
        r = (1.-factor_min)+(factor_min)*(np.tanh(2.5)+t)/(2*np.tanh(2.5))
        mat, lu = factor_state(pilot, r)
        state = np.zeros(m.size, dtype=np.longdouble)
        state[m.free] = refine(mat, lu, m.force[m.free])
        stress = np.einsum("ab,bi,ci->ca", pilot.constitutive, pilot.center, state[m.dofs])
        vm, _ = von_mises(stress)
        return np.r_[(r/(.2+.8*r)*vm/pilot.stress_limit-1.)[pilot.stress_cells],
                     -state[pilot.nodes]/pilot.displacement_limit-1.]
    h = 1e-5
    gp = refined_constraints(x+h*direction)
    gm = refined_constraints(x-h*direction)
    selected = np.r_[np.searchsorted(stress_ids, si),
                     pilot.nstress+np.searchsorted(pilot.nodes, di)].astype(int)
    fd = (gp[selected]-gm[selected])/(2*h)
    error = float(np.max(abs(fd-jac.T @ direction)/np.maximum(1., abs(fd)))) if count else 0.
    difference_method = "centered"
    if error > 2e-5 and count:
        # Exact-stiffness fields can be ill-conditioned. A larger step on
        # interior cells reduces solve noise, then Richardson extrapolation
        # removes the leading centered-difference truncation error.
        direction = np.sin(.4*np.arange(pilot.ns))*((x > .3) & (x < .9))
        def centered(step):
            plus = refined_constraints(x+step*direction)
            minus = refined_constraints(x-step*direction)
            return (plus[selected]-minus[selected])/(2*step)
        fd = (4*centered(.025)-centered(.05))/3
        error = float(np.max(abs(fd-jac.T @ direction)/np.maximum(1., abs(fd))))
        difference_method = "interior_richardson"
    if error > 2e-5:
        raise ValueError(f"local derivative mismatch {error}")
    families = data.get("constrained_families", ["stress", "displacement"])
    violation = max(0., float(gs.max()), float(gd.max()) if "displacement" in families else 0.)
    return dict(volume=float(rho.mean()), stress_utilization=float(gs.max()+1),
                displacement_utilization=float(gd.max()+1), constrained_families=families,
                active_tolerance=active_tolerance, stress_candidates=len(si),
                displacement_candidates=len(di), objective_gradient_scale=scale,
                projected_stationarity=float(np.max(abs(r[:pilot.ns]))),
                complementarity=float(np.max(abs(r[pilot.ns:]))) if count else 0.,
                maximum_violation=violation, directional_relative_error=error,
                difference_method=difference_method, state_precision="extended_residual_refinement",
                multiplier_fit_norm=fit_norm,
                multiplier_fit_success=bool(fit.success) if count else True,
                fitted_multipliers=lam.astype(float).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--active-tolerance", type=float, choices=(1e-4, 1e-3, 1e-2), default=1e-3)
    parser.add_argument("--fit-norm", choices=("least_squares", "maximum"), default="least_squares")
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.field, args.active_tolerance, args.fit_norm),
                                      indent=2, allow_nan=False)+"\n")
