"""Extended-precision residual refinement for ill-conditioned bracket audits."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from l_bracket_stress_reference import von_mises
from rutsch_volume_al_pilot import Pilot


def factor_state(pilot, rho):
    """Assemble in extended precision and factor the free system in double."""
    model = pilot.model
    floor = pilot.stiffness_floor
    modulus = np.longdouble(pilot.young) * (floor+(1.-floor)*rho.astype(np.longdouble)**3)
    entries = modulus[:, None, None] * pilot.unit.astype(np.longdouble)
    matrix = coo_matrix((entries.ravel(), (model.rows, model.cols)),
                        shape=(model.size,)*2).tocsc()
    free_matrix = matrix[model.free][:, model.free]
    return free_matrix, splu(free_matrix.astype(float))


def refine(free_matrix, factor, rhs, transpose=False):
    """Use double factors for corrections to an extended-precision residual."""
    operator = free_matrix.T if transpose else free_matrix
    trans = "T" if transpose else "N"
    rhs = np.asarray(rhs, dtype=np.longdouble)
    solution = factor.solve(rhs.astype(float), trans=trans).astype(np.longdouble)
    for _ in range(3):
        residual = rhs - operator @ solution
        solution += factor.solve(residual.astype(float), trans=trans).astype(np.longdouble)
    return solution


class RefinedPilot(Pilot):
    """The local response and adjoint evaluated with refined state solves."""
    refined_state = True

    def evaluate(self, x, beta, multipliers, penalties, gradient=True, details=False):
        m = self.model
        rho, dr = self.project(self.filter @ x+self.filter_offset, beta)
        matrix, factor = factor_state(self, rho)
        u = np.zeros(m.size, dtype=np.longdouble)
        u[m.free] = refine(matrix, factor, m.force[m.free])
        stress = np.einsum("ab,bi,ci->ca", self.constitutive, self.center, u[m.dofs])
        vm, dvm = von_mises(stress)
        den = self.epsilon+(1.-self.epsilon)*rho
        relax = rho/den
        gs = (relax*vm/self.stress_limit)[self.stress_cells]-1.
        gd = -u[self.nodes]/self.displacement_limit-1.
        g = np.asarray(np.r_[gs, gd], dtype=float)
        h = np.maximum(0., multipliers+penalties*g)
        value = float(rho.mean()+np.sum((h*h-multipliers*multipliers)/(2*penalties)))
        metrics = dict(volume=float(rho.mean()), stress_utilization=float(gs.max()+1.),
                       displacement_utilization=float(gd.max()+1.),
                       maximum_violation=float(max(0., g.max())))
        if not gradient:
            return value, g, metrics
        hs = np.zeros(self.ns)
        hs[self.stress_cells] = h[:self.nstress]
        local = np.einsum("c,ca,ab,bi->ci", hs*relax/self.stress_limit, dvm,
                          self.constitutive, self.center)
        rhs = np.zeros(m.size, dtype=np.longdouble)
        np.add.at(rhs, m.dofs.ravel(), local.ravel())
        rhs[self.nodes] -= h[self.nstress:]/self.displacement_limit
        adj = np.zeros(m.size, dtype=np.longdouble)
        adj[m.free] = refine(matrix, factor, rhs[m.free], transpose=True)
        contraction = np.einsum("ci,ij,cj->c", adj[m.dofs], self.unit, u[m.dofs])
        physical = (1./self.ns+hs*self.epsilon/den**2*vm/self.stress_limit
                    -3*self.young*(1.-self.stiffness_floor)*rho**2*contraction)
        dx = np.asarray(self.filter.T @ (dr*physical), dtype=float)
        return (value, dx, g, metrics) if details else (value, dx)
