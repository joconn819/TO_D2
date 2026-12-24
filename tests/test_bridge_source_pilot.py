"""Check the source-aligned quarter model against a full-domain Q1 solve."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"benchmarks"))
try:
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    from bridge_source_pilot import Bridge, _CORNERS, stiffness
except ImportError:
    np = None


@unittest.skipIf(np is None, "NumPy and SciPy required")
class SourceBridgeTests(unittest.TestCase):
    def test_quarter_symmetry_and_geometry(self):
        problem = Bridge(4, 2, 4)
        x, y, z = problem.axes
        self.assertAlmostEqual(problem.volumes[problem.passive].sum()/problem.volumes.sum(), 2/88)
        self.assertAlmostEqual(problem.rhs.sum(), -.25)
        np.testing.assert_allclose(problem.filter @ np.ones(len(problem.design)), 1)
        quarter, _, _ = problem.evaluate(np.full(len(problem.design), .1), 1.)
        # Reflect the two symmetry planes and assemble the complete domain.
        xx = np.r_[x, 5-x[-2::-1]]
        yy = np.r_[y, 1-y[-2::-1]]
        axes = (xx, yy, z)
        nx, ny, nz = (len(a)-1 for a in axes)
        size = 3*(nx+1)*(ny+1)*(nz+1)
        rows, cols, values = [], [], []
        rhs = np.zeros(size)
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    corners = _CORNERS + [i, j, k]
                    ids = ((corners[:, 2]*(ny+1)+corners[:, 1])*(nx+1)+corners[:, 0])
                    dofs = (3*ids[:, None]+np.arange(3)).ravel()
                    dx, dy, dz = (a[t+1]-a[t] for a, t in zip(axes, (i, j, k)))
                    modulus = 1 if z[k] >= 1-2/88-1e-12 else 1e-9+(1-1e-9)*.1
                    ke = modulus*stiffness(round(dx, 13), round(dy, 13), round(dz, 13))
                    rows.extend(np.repeat(dofs, 24))
                    cols.extend(np.tile(dofs, 24))
                    values.extend(ke.ravel())
                    if k == nz-1:
                        np.add.at(rhs, 3*ids[_CORNERS[:, 2] == 1]+2, -.2*dx*dy/4)
        matrix = coo_matrix((values, (rows, cols)), shape=(size, size)).tocsr()
        nodes = np.indices((nz+1, ny+1, nx+1))
        fixed_nodes = np.flatnonzero(((nodes[0] == 0) &
            ((xx[nodes[2]] <= 17/88+1e-12) | (xx[nodes[2]] >= 5-17/88-1e-12))).ravel())
        fixed = (3*fixed_nodes[:, None]+np.arange(3)).ravel()
        free = np.setdiff1d(np.arange(size), fixed)
        u = np.zeros(size)
        u[free] = spsolve(matrix[free][:, free], rhs[free])
        self.assertAlmostEqual(rhs.sum(), -1.)
        self.assertAlmostEqual(float(rhs @ u), 4*quarter, delta=abs(4*quarter)*1e-7)

    def test_volume_update(self):
        problem = Bridge(4, 2, 4)
        x = np.full(len(problem.design), .1)
        _, gradient, _ = problem.evaluate(x, 3.)
        updated = problem.update(x, gradient)
        self.assertAlmostEqual(float(problem.volume_gradient @ updated), .1, places=9)
        self.assertLessEqual(float(np.max(np.abs(updated-x))), .1+1e-12)


if __name__ == "__main__":
    unittest.main()
