"""Scalar Q1 thermal compliance for the bounded classical NAND pilot."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


class HeatProblem:
    def __init__(self, nx):
        ny = nx // 2
        h = 1 / ny
        # Square Q1 cell with row-major nodes. Tensor products integrate
        # the two gradient terms separately.
        mass = np.array([[2., 1.], [1., 2.]]) / 6
        stiffness = np.array([[1., -1.], [-1., 1.]])
        self.unit = np.kron(mass, stiffness) + np.kron(stiffness, mass)
        nodes = np.arange((ny+1)*(nx+1)).reshape(ny+1, nx+1)
        self.cells = nodes[:-1, :-1].reshape(-1, 1) + [0, 1, nx+1, nx+2]
        self.free = nodes[:, 1:].ravel()
        self.load = np.zeros(nodes.size)
        np.add.at(self.load, self.cells, h*h/4)
        np.add.at(self.load, nodes[:-1, -1], h/4)
        np.add.at(self.load, nodes[1:, -1], h/4)

    def solve(self, density, return_system=False):
        k = .001 + .999*density.ravel()**3
        entries = k[:, None, None]*self.unit
        rows, cols = np.broadcast_arrays(self.cells[:, :, None], self.cells[:, None, :])
        matrix = coo_matrix((entries.ravel(), (rows.ravel(), cols.ravel())),
                            shape=(self.load.size,)*2).tocsr()
        t = np.zeros_like(self.load)
        t[self.free] = spsolve(matrix[self.free][:, self.free], self.load[self.free])
        local = t[self.cells]
        energy = np.sum((local @ self.unit)*local, axis=1)
        result = dict(compliance=float(t @ self.load),
                      gradient=-3*.999*density**2*energy.reshape(density.shape))
        if return_system:
            result.update(temperature=t, stiffness=matrix, free_dofs=self.free)
        return result
