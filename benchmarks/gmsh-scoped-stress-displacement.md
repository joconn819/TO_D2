# Separate stress and displacement loads on a Gmsh L-bracket

The [2D case](../cases/l-bracket-scoped-stress-displacement-2d.json) solves
two independent linear-elastic states on one density field. The downward
resultant supplies compliance and the KS von Mises stress constraint. The
horizontal resultant supplies the displacement magnitude at (0.8, 0.2).
Each response has its own upper bound, scale, and design derivative. The
optimizer receives both inequalities and the volume constraint. The shared
stiffness matrix is reused for the states and displacement adjoint.

The input uses `load.aggregation = "single"`, `load.objective_case`, and
two named `load.cases` with `resultant` vectors. Each constraint selects
its load with `load_case`. The primary load must point downward and the
stress constraint must select that load. The displacement constraint selects
the other load. Both resultants are distributed over the same named Gmsh
boundary. Projection along a specified direction is also available. The
Gmsh path is restricted to 2D Q1, NAND, MMA, and the supported uniform
quadrilateral meshes. The generated cantilever paths support their own
named load definitions.

## Results

The cold 20-update Serial run reduces compliance from 1678.03 to 702.46.
The final stress is 32.718746 against 32.718912, displacement is 283.0996
against 470, and material volume fraction is 0.398080 against 0.4.
The stress is near its bound and displacement is inactive. The
[tightened-bound warm start](../cases/l-bracket-scoped-stress-displacement-2d-tight.json)
uses a displacement limit of 283.2. After 20 further updates, compliance
is 603.64, stress is 32.718526, displacement is 275.6692, and volume is
0.399256. Displacement remains inactive. Both runs stop at their update
limits. These results do not establish stationarity or mesh convergence.

An independent SciPy Q1 reassembly of all four final fields matches compliance,
KS stress and displacement within 3.5e−12 relative. Its maximum free-system
residual is 3.8e−13. See the [independent audit](../docs/assets/data/gmsh-scoped-bracket-20261225/independent-q1.json).

The finite-difference regression checks stress and displacement gradients,
including directional projection. A warm-start first-step check confirms that
relaxing either response bound changes the design. The regression also verifies
that scaling one load leaves
the other response unchanged. The feasible line search checks both bounds
on accepted iterates. Serial and CUDA final densities differ by at most
1.37e-11 for the cold case and 1.86e-12 for the warm case. The CUDA build
uses portable design kernels, with Gmsh state assembly and sparse solves
on the host.

![Separate loads and final density](../docs/assets/data/gmsh-scoped-bracket-20261225/bracket.svg)

[Archived comparisons](../docs/assets/data/gmsh-scoped-bracket-20261225/parity.json)
and [cold Serial constraint history](../docs/assets/data/gmsh-scoped-bracket-20261225/final-serial.response-constraints.csv)
provide the numerical evidence. The orange dot marks the displacement sample.

## Reproduction

```bash
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 tools/topd2.py run cases/l-bracket-scoped-stress-displacement-2d.json --executable build/repo-serial/projection-bin/topd2 --backend serial --output-dir /tmp/bracket --no-realization
python3 tests/check_gmsh_scoped_loads.py build/repo-serial/projection-bin/topd2 serial
python3 tests/check_gmsh_scoped_loads.py build/repo-cuda/projection-bin/topd2 cuda
python3 benchmarks/check_gmsh_scoped_bracket.py
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/audit_gmsh_scoped_q1.py
```
