"""Reassemble archived 2D Gmsh bracket fields independently with SciPy Q1."""
import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import logsumexp

from check_gmsh_scoped_bracket import DATA, rows
from l_bracket_stress_reference import element_operators, von_mises


def audit(label, backend):
    centers = rows(f"{label}-{backend}.cell-centers.csv")
    rho = np.array([float(r["density"]) for r in rows(f"{label}-{backend}.density.csv")])
    expected = json.loads((DATA / f"{label}-{backend}.json").read_text())
    return audit_field(centers, rho, expected, (0., -1.), (1., 0.), (16, 4))


def audit_field(centers, rho, expected, primary, secondary, point):
    ij = np.rint(np.array([[float(r["x_center"]), float(r["y_center"])]
                           for r in centers])*20-.5).astype(int)
    corners, quadrature, b, d, ke = element_operators((.05, .05), .25)
    nodes = sorted({tuple(p) for cell in ij for p in cell+corners})
    lookup = {p: i for i, p in enumerate(nodes)}
    dofs = np.array([[2*lookup[tuple(p)]+c for p in cell+corners for c in range(2)] for cell in ij])
    modulus = .001+.999*rho**3
    matrix = coo_matrix(((modulus[:, None, None]*ke).ravel(),
                         (np.repeat(dofs, 8, axis=1).ravel(),
                          np.tile(dofs, (1, 8)).ravel())),
                        shape=(2*len(nodes), 2*len(nodes))).tocsc()
    fixed = [2*i+c for i, (x, y) in enumerate(nodes) if y == 20 and x <= 8 for c in range(2)]
    free = np.setdiff1d(np.arange(matrix.shape[0]), fixed)
    factor = splu(matrix[free][:, free])
    forces = np.zeros((matrix.shape[0], 2))
    for x in (19, 20):
        node = lookup[(x, 8)]
        forces[2*node:2*node+2, 0] = np.asarray(primary)/2
        forces[2*node:2*node+2, 1] = np.asarray(secondary)/2
    states = np.zeros_like(forces)
    states[free] = factor.solve(forces[free])
    residual = np.linalg.norm((matrix @ states-forces)[free], axis=0)/np.linalg.norm(forces[free], axis=0)
    strain = np.einsum("qai,ci->cqa", b, states[dofs, 0])
    stress = np.einsum("ab,cqb,c->cqa", d, strain, modulus)
    vm, _ = von_mises(stress)
    points = (ij[:, None, :]+quadrature[None, :, :])*.05
    x, y = points[:, :, 0], points[:, :, 1]
    mask = (y < .9) & (np.hypot(x-.4, y-.4) >= .1) & (np.hypot(x-.975, y-.4) >= .1)
    ks = logsumexp(2*vm[mask])/2
    tip = lookup[tuple(point)]
    displacement = np.linalg.norm(states[2*tip:2*tip+2, 1])
    actual = {"final_compliance": forces[:, 0] @ states[:, 0],
              "final_ks_von_mises_stress": ks, "final_displacement": displacement}
    errors = {k: float(abs(v-expected[k])/max(1., abs(expected[k]))) for k, v in actual.items()}
    assert max(errors.values()) < 2e-9, errors
    assert max(residual) < 1e-9, residual
    return {"relative_response_errors": errors, "maximum_free_residual": float(max(residual))}


if __name__ == "__main__":
    report = {f"{label}-{backend}": audit(label, backend)
              for label in ("final", "tight") for backend in ("serial", "cuda")}
    print(json.dumps(report, indent=2))
