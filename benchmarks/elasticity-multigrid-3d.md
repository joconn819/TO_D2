# Three-dimensional elasticity geometric multigrid

The Serial Q1 cantilever path supports CGMG on a globally refined hierarchy.
The generated grid must have `nx=2*ny`, `nz=ny` and power-of-two
`ny >= 2`. The clamped face is constrained on every level. Coarse cell
moduli are averages of their active descendants. The V-cycle uses symmetric
Chebyshev smoothing and a dense coarse solve.

The generated uniform 3D mesh also reuses one unit-modulus element matrix
for assembly and sensitivities. A matched four-update legacy-path pilot
has identical compliance histories before and after this change.

On the 8×4×4 pilot, the five CGMG solves use 9, 9, 10, 12 and 12
iterations. CG-Jacobi uses 54, 55, 58, 59 and 59. The largest relative
compliance difference is 3.35e−11. Both maintain volume 0.4 and true
residuals below 5.0e−9. A heterogeneous fixed-operator test also checks
the recomputed residual.

The [pilot artifacts](../docs/assets/data/elasticity-multigrid-3d-20261215/pilot/)
include histories, solver traces and resolved cases. The `old` and `new`
directories preserve the legacy-path cache comparison. Scale qualification
is recorded separately when the bounded large runs finish.

```sh
ulimit -v 4194304
python3 tools/cmake_build.py build/repo-serial --parallel 1
ctest --test-dir build/repo-serial -R elasticity_multigrid_3d --output-on-failure --parallel 1
```

## Large probes

On 64×32×32, the 20-update default probe took 58.4 seconds and used
280 total CG iterations over 21 solves. Its maximum true residual was
4.48e−9. The first 21 compliance values agree with the earlier Jacobi
history within 4.85e−10 relative. The high-cost probe took 263.1 seconds
and used 314 CG iterations over 23 solves, with maximum residual 4.38e−9.
Its final compliance 0.2643678020 agrees with the earlier screen.
Both volume fractions were 0.4.

The [probe records](../docs/assets/data/elasticity-multigrid-3d-20261215/probes/comparisons.json)
include resource and solver traces. Other runs were active during these
measurements, so wall times include contention. The longer fresh and repeat
runs use the 3,600-second per-case cap and the unchanged 0.01 design-change
tolerance. Their results remain open.
