"""Extended-precision residual refinement for ill-conditioned bracket audits."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu


def factor_state(pilot, rho):
    """Assemble in extended precision and factor the free system in double."""
    model = pilot.model
    modulus = np.longdouble(pilot.young) * rho.astype(np.longdouble)**3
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
