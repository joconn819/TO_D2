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
measurements, so wall times include contention.

## Full default-stack convergence

The 64×32×32 default stack completed 267 updates and met the 0.01
design-change tolerance. Fresh and repeat runs took 723.4 s and 720.6 s,
used 248,401,920 and 243,101,696 bytes peak RSS, and both finished at
compliance 0.14374252323086545 and volume 0.40000000000004143. The maximum
recomputed constrained-system residual was 4.9994e−9. The histories are
byte-identical, and all 268 solver records match after timing fields are
excluded.

The preserved CG-Jacobi extension also converged at update 267, in 2,585.5 s.
Across all 268 history rows, the CGMG compliance differs by at most
1.10e−10 absolute and volume by at most 1.56e−14. The CGMG fresh run was
3.58 times faster on this machine. Its peak RSS was about 248 MiB.

The high-cost stress stack retained its 350-update budget and 3,600-second
per-case limit, but the fresh run reached the time limit and was terminated
with exit −9. It produced no completed response or manifest, so residual,
volume, and convergence gates cannot be evaluated. The earlier 20-update
high-cost probe passed residual and volume gates.

A separate 225-update extension completed in 2,712.5 s. It reached the final
RAMP and projection values, passed volume 0.4 and the 1e−8 true-residual gate,
and stopped at the update limit with maximum design change 0.1. Final
compliance is 0.2628050649, volume is 0.4000000000000015, maximum recomputed
residual is 4.9849e−9, and peak RSS is 251,068,416 bytes. This provides a
complete high-cost history while leaving the 0.01 convergence target unmet.

The [convergence archive](../docs/assets/data/c3-mg3d-convergence-20261215/summary.json)
contains the fresh and repeat default runs and the time-censored 350-update
stress attempt. The [225-update extension archive](../docs/assets/data/c3-mg3d-stress-225-20261215/summary.json)
contains its history, solver trace, and scale manifest.
