# Dense versus sparse UMFPACK KKT factorization for elasticity SAND

The equality-SQP adapter preserves sparse equality and active-constraint rows
through scaling, active-set changes, and KKT assembly. For elasticity SAND
cases whose initial packed KKT size (`variables + equalities`) exceeds 1,000,
production uses deal.II SparseDirectUMFPACK to assemble `[H Aᵀ; A −δI]`
directly in sparse storage. The full BFGS Hessian `H` remains dense.

## Matched 16×8 two-load probes

Both runs below start from the uniform density and use radius 0.25, a 1e6 BFGS
reset threshold, one thread, and a 4 GiB memory cap. The dense result is the
archived 100-update probe before enabling the sparse backend; the sparse result
uses the new backend.

| Backend | Updates / stop | Final weighted compliance | Stationarity | QP solves | QP time | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Dense Gaussian | 99 · iteration limit | 5.40652 | 12.059 | 294 | 163.52 s | 168.08 s | 104,956 KiB |
| Sparse UMFPACK | 99 · iteration limit | 5.75877 | 2.8503 | 265 | 32.17 s | 36.48 s | 183,760 KiB |

Both retain PDE residuals near 5e−15 and independent per-load NAND gaps below
8.9e−14. The 100-update trajectories differ, so this comparison does not claim
history parity. Sparse factorization cuts measured QP time by 5.1× and wall time
by 4.6× in this bounded run; peak RSS rises by 75%.

After sparse-row Jacobian and KKT assembly were connected, the same sparse
100-update probe reproduced the archived sparse trajectory exactly at the
recorded compliance (5.7587713745), stationarity (2.850293993), and all 265 QP
solves. Equality-Jacobian assembly fell from 1.1785 s to 0.0657 s. QP time fell
from 32.17 s to 30.48 s and wall time from 36.48 s to 32.01 s; peak RSS fell
from 183,760 to 144,668 KiB. This matched fixed-budget result isolates the
sparse-row implementation change. It still stops at the 100-update cap.

With a 1,000-update cap, the dense run reaches its cap at update 999 with
stationarity 4.958e−6 and compliance 3.41933 (35:29.57, 110,204 KiB). The sparse
run stops feasible and stationary at update 859 with stationarity 4.209e−7 and
compliance 3.39184 (7:31.86, 190,536 KiB). Its 2,953 QP solves take 416.54 s,
versus 3,536 solves and 2,086.96 s for the dense run. Per-load PDE residuals
are 7.56e−15 and 5.64e−15; independent NAND compliance gaps are 3.61e−14 and
1.47e−14. Sparse factorization reduces total runtime by 4.7× and QP time by
5.0× while using 73% more peak RSS.

A same-density warm-start check also passes feasible-and-stationary with both
backends. Dense Gaussian uses 10 QP solves and 6.98 s of QP time; sparse UMFPACK
uses 7 and 0.834 s. Wall time is 7.25 s dense and 1.10 s sparse. Stationarity
is 9.65e−7 and 3.61e−8 respectively, with independent NAND gaps below 8.2e−14.
These archived dense/sparse factorization results used the earlier adapter that
materialized a dense KKT matrix before UMFPACK; the next section reruns them with
direct sparse-row equality and KKT assembly.

## Direct sparse-row equality and KKT assembly

The SQP now preserves sparse equality rows through scaling and active-set
operations. UMFPACK receives the dense BFGS Hessian plus sparse active rows and
assembles the KKT blocks directly, without a dense Jacobian or dense KKT copy.
The existing 16×8 two-load 100-update probe matches the archived sparse path
exactly: compliance 5.7587713745, stationarity 2.850293993, and 265 QP solves.
Jacobian assembly drops from 1.1785 s to 0.0657 s, QP time from 32.17 s to
30.48 s, wall time from 36.48 s to 32.01 s, and peak RSS from 183,760 to
144,668 KiB.

A fresh 1,000-update-cap run reaches feasible-and-stationary status at update
859 with the same final compliance 3.391842 and stationarity 4.209e−7. It uses
2,953 QP solves and maximum KKT dimension 1,466. Relative to the archived
sparse-factorization run, Jacobian assembly falls from 10.21 s to 0.577 s, QP
time from 416.54 s to 399.00 s, wall time from 7:31.86 to 6:50.61, and peak
RSS from 190,536 to 148,328 KiB. PDE residuals are 7.56e−15 and 5.64e−15;
independent per-load NAND gaps are 3.61e−14 and 1.47e−14. This rerun confirms
the feasible-and-stationary result with the direct sparse-row path. At this
point the full BFGS Hessian and state-restoration solve were still dense.

The initial equilibrium and feasibility-restoration solves now also use the
sparse state Jacobian with UMFPACK, reusing one factorization for all load RHS
at a given density. The fresh 16×8 uniform-start run again stops feasible and
stationary, at update 785 with compliance 3.419329, stationarity 7.538e−7,
2,873 QP solves, and maximum KKT dimension 1,466. Wall time is 6:51.66 and
peak RSS is 147,420 KiB under the same 4 GiB address-space cap. PDE residuals
are 5.19e−15 and 6.83e−15; independent NAND gaps are 9.43e−14 and 2.07e−14.
The trajectory and final point differ from the preceding run, so this is a
second stationary result rather than a history-parity claim. The 8×4 single-
and two-load controls also reach stationarity (4.56e−7 at 88 updates and
6.65e−7 at 58 updates).

## Limited-memory matrix-free result

The large-tier configuration now uses a dynamically scaled 12-pair L-BFGS
Hessian with matrix-free restarted GMRES. The Schur preconditioner assembles
`A B⁻¹ Aᵀ + δI` by applying the limited-memory inverse Hessian to the sparse
constraint rows, then factors that matrix with UMFPACK.

On the same 16×8 two-load uniform start, this path stops feasible and
stationary after 365 updates: compliance 3.512735978, projected stationarity
7.076e−7, per-load PDE residuals 5.78e−15 and 5.12e−15, and independent NAND
gaps 1.18e−14 for both load cases. It uses 1,634 GMRES iterations, 3,268 KKT
matvecs, and reaches a maximum true relative KKT residual of 8.22e−9 against
the configured 1e−7 tolerance. Wall time is 2:25.97 and peak RSS is 139,016
KiB. The matched direct sparse-KKT limited-memory run reaches the same
stationary point at update 467 (2:49.36 and 143,528 KiB).

This result is distinct from the full-BFGS sparse-restoration stationary point
at compliance 3.419329; the limited-memory point has 2.7% higher compliance.
It verifies one grid and one initial design, not objective parity, robust
initialization, or mesh convergence. The density, histories, diagnostics,
resolved case, and resource trace are archived in the
[matrix-free run record](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-lbfgs-dynamic-scale-matrix-free-365/).

## Three-start matrix-free screen

The same 16×8 two-load matrix-free L-BFGS configuration also passes from
x-striped and y-striped initial densities. Together with the uniform run above,
all three starts stop feasible and stationary. Each uses dynamically scaled
12-pair L-BFGS, restarted GMRES, and the exact sparse inverse-Hessian Schur
factor.

| Start | Updates | Compliance | Stationarity | Max PDE residual | Max NAND gap | GMRES iterations | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform | 365 | 3.512735978 | 7.076e−7 | 5.78e−15 | 1.18e−14 | 1,634 | 2:25.97 | 139,016 KiB |
| x stripes | 380 | 3.417822551 | 6.799e−7 | 4.09e−15 | 4.39e−14 | 1,658 | 2:31.90 | 141,772 KiB |
| y stripes | 439 | 3.420147718 | 6.670e−7 | 9.83e−15 | 7.46e−14 | 2,420 | 3:41.20 | 142,760 KiB |

The stationary points differ. The x-striped compliance is marginally lower than
the full-BFGS sparse-restoration value of 3.419329; the uniform-start limited
memory result is 2.7% higher. This is evidence of three-start feasibility on
one mesh, not broad initialization robustness, objective parity, mesh
convergence, or larger-tier resource qualification. See the [x-striped run
record](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-lbfgs-x-stripes-matrix-free-380/)
and [y-striped run
record](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-lbfgs-y-stripes-matrix-free-439/).

## 24×12 refined-mesh runs

The case preflight and runtime envelope admit up to 288 elasticity cells, 700
Q1 state DoFs per load, and a 3,000-dimensional base optimizer system. Dense
small-tier cases retain the 768 packed-variable gate. The 24×12 two-load case
has 288 design cells, 650 state DoFs per load, 1,588 packed variables, and a
2,888-dimensional base system. Active bounds can increase the measured KKT
dimension beyond that base size.

| Run | Updates | Compliance | Stationarity | Max PDE residual | Max NAND gap | QP solves | GMRES iterations | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original x-striped, short budget | 49 | 10.251738 | 4.572e−1 | 1.36e−14 | 1.79e−13 | 76 | 152 | 1:07.70 | 308,696 KiB |
| Original x-striped | 399 | 3.563940 | 1.571e−2 | 6.61e−15 | 1.99e−13 | 997 | 1,994 | 16:35.60 | 388,004 KiB |
| Density-only continuation from 399 | 199 | 3.461480 | 1.156 | 7.14e−15 | 9.01e−14 | 772 | 1,715 | 13:47.45 | 398,012 KiB |
| Original x-striped | 599 | 3.367520 | 4.820e−3 | 1.04e−14 | 3.85e−13 | 1,527 | 3,057 | 26:19.33 | 402,988 KiB |
| Original x-striped, 1,200-update budget | 918 | 3.337842 | 6.335e−7 | 8.53e−15 | 2.55e−14 | 2,659 | 5,321 | 48:27.82 | 408,520 KiB |
| Uniform start, 1,200-update budget | 1,199 | 3.567802 | 5.025e−2 | 1.11e−14 | 6.46e−14 | 3,409 | 6,818 | 1:03:16 | 398,296 KiB |
| X-striped, low-rank Woodbury Schur, 1,200-update budget | 1,199 | 3.389447 | 3.090e−5 | 8.88e−15 | 7.26e−14 | 3,617 | 7,240 | 3:30.84 | 99,408 KiB |
| X-striped, low-rank Woodbury Schur, 1,800-update budget | 1,258 | 3.389446 | 8.602e−7 | 8.88e−15 | 7.26e−14 | 3,866 | 7,738 | 3:41.68 | 98,968 KiB |
| Uniform, low-rank Woodbury Schur, 1,800-update budget | 1,571 | 3.544433 | 9.039e−7 | 1.07e−14 | 2.50e−13 | 4,616 | 9,235 | 4:23.18 | 393,044 KiB |
| Y-striped, low-rank Woodbury Schur, 1,800-update budget | 1,593 | 3.348989 | 6.696e−7 | 9.77e−15 | 1.57e−13 | 5,296 | 10,826 | 5:38.13 | 404,460 KiB |

The 918-update run stops feasible and stationary at the 1e−6 gate, with per-load
PDE residuals 8.53e−15 and 6.61e−15 and independent NAND gaps 2.55e−14 and
1.53e−14. The full-Schur uniform-start 1,200-update run passes equilibrium and independent
NAND checks but reaches its cap at stationarity 5.025e−2 and compliance 3.567802.
With the Woodbury route, x-striped, uniform, and y-striped starts all pass
stationarity at updates 1,258, 1,571, and 1,593, with compliances 3.389446,
3.544433, and 3.348989. Peak RSS is trajectory dependent: about 99 MiB for
x stripes, 393 MiB for uniform, and 404 MiB for y stripes. The 599- and
399-update runs are earlier capped trajectories; restarting from only the
399-update density improves objective but reinitializes L-BFGS curvature and
ends at stationarity 1.156. Three stationary starts are not mesh convergence.
The [low-rank Woodbury stationary archive](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-woodbury-stationary-1258/),
[low-rank Woodbury uniform stationary archive](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-uniform-woodbury-stationary-1571/),
[low-rank Woodbury y-striped stationary archive](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-y-stripes-woodbury-stationary-1593/),
The [low-rank Woodbury 1,199-update archive](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-woodbury-1199-update-cap/),
[stationary 918-update archive](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-stationary-918/),
[uniform-start 1,199-update archive](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-uniform-matrix-free-1199-update-cap/),
[599-update archive](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-599-update-cap/),
[399-update archive](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-399-update-cap/),
[density-only continuation](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-density-continuation-199-update-cap/),
[49-update diagnostic](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-49-update-cap/),
and [interrupted attempt](../docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-interrupted-20min/)
retain the density, iteration trace, linear-solve record, and resource data.

## Exact low-rank Schur implementation status

The measured per-QP cost was dominated by rebuilding and factoring the exact
Schur complement with the full limited-memory inverse applied to every equality
row. A rank-12 L-BFGS inverse has a scalar base plus at most 24 retained update
columns, so the exact Schur matrix can be solved as sparse
`alpha A Aᵀ + δI` plus a small Woodbury correction. The production matrix-free
elasticity SAND setup now uses this path, with the previous exact Schur factory
retained as a fallback. The serialized build passes under the 4 GiB cap. A
matched 24×12 x-striped run reaches stationarity 8.60e−7 at update 1,258 in
3:41.68 with 98,968 KiB peak RSS, compared with update 918 in 48:27.82 and
408,520 KiB for the earlier full-Schur route. QP solve time falls from 2,907.6 s
to 213.1 s. PDE and independent NAND checks pass; the maximum true KKT residual
is 9.23e−8. The same Woodbury trajectory at a 1,200-update cap had stationarity
3.09e−5, then reached the gate with 58 additional updates. Its stationary
compliance is 3.389446 versus 3.337842 on the earlier route, so the endpoints
differ despite both passing stationarity. The speed and resource improvement is
measured; broader starts and mesh quality remain open.

## 32×16 nested refined-tier run

| Start/path | Updates | Compliance | Stationarity | Max PDE residual | Max NAND gap | QP solves | GMRES iterations | Max KKT dimension | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| X-striped, low-rank Woodbury Schur | 1,495 | 3.795789 | 4.400e−7 | 1.85e−14 | 1.76e−13 | 4,897 | 9,803 | 5,479 | 12:13.24 | 1,008,156 KiB |
| Uniform, low-rank Woodbury Schur | 1,598 | 3.509122 | 7.972e−7 | 1.32e−14 | 1.43e−13 | 5,280 | 10,581 | 5,483 | 13:05.82 | 1,057,412 KiB |

The 32×16 case has 512 design cells, 1,122 Q1 state DoFs per load, 2,756
packed variables, and a 5,000-dimensional base optimizer system. This is the
first two-load run beyond the previous 24×12 tier; it stops feasible and
stationary under a 4 GiB memory cap. The [run archive](../docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-x-stripes-woodbury-stationary-1495/)
retains the input, initial field, VTU, optimization/linear-solve records, and
resource report.

The same x-striped Woodbury start reaches compliance 3.417823 on 16×8 and
3.389446 on 24×12, compared with 3.795789 on 32×16. At 32×16, a uniform
start also stops stationary, at compliance 3.509122 after 1,598 updates; the
two stationary endpoints differ by about 8.0%. Both 32×16 trajectories stay
under 1.1 GiB peak RSS. These starts add initialization evidence at the refined
tier, but they use identity density mapping and zero filter radius. The x-start
sequence is not monotone with resolution, and none of these runs preserves a
positive physical length scale. Treat these as resolution, initialization, and
resource screens, not mesh convergence. A fixed-length-scale formulation and
coarse/fine reanalysis remain necessary. See the [uniform-start archive](../docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-uniform-woodbury-stationary-1598/README.md).

## Fixed physical filter · first stationary rung

The active-set solver now permits a selected bound to leave the working set when
its multiplier is negative. Iteration traces split bound dual violation from
ordinary inequality dual violation and report the worst bound index/side. This
removes the filtered-run dual floor observed with 94 active bounds.

| Grid/start | Physical radius | Updates | Compliance | Stationarity | Active bounds | Bound dual violation | Max PDE residual | Max NAND gap | Max relative KKT residual | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16×8 uniform | 0.1875 | 673 | 7.140652 | 8.535e−7 | 92 | 0 | 5.83e−15 | 3.62e−14 | 9.33e−8 | 1:28.17 | 83,720 KiB |

The radius is physical on the 2×1 domain, equal to 1.5 cell spacings at 16×8
and 3 spacings at 32×16. The coarse case passes the stationarity gate and
independent NAND check. A matching uniform-start 32×16 run at the same radius
failed before an optimization summary was written: KKT GMRES reached 10,000 iterations at relative residual 1.02e−4 after regularization retries (2:29:20 wall, 931,264 KiB peak RSS). The configured 2,400-update limit was not confirmed as reached, and objective, stationarity, and per-load residuals are unavailable. No fixed-length-scale mesh comparison can yet be made. See the [fine-grid solver-failure record](../docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-filter01875-uniform-kkt-gmres-failure-2400/README.md) and the
[stationary coarse archive](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-filter01875-uniform-stationary-673/README.md).

## Fixed physical density-filter diagnostics

The elasticity SAND callback now maps design values to physical densities with
a row-normalized, distance-weighted filter in physical domain units. The sparse
PDE Jacobian applies the filter chain rule, and the volume gradient uses the
transpose map. Radius zero retains the original identity path. A serialized
4 GiB-capped build succeeds. The first fixed-radius experiments use radius
0.25 on the 2×1 16×8 cantilever (two cells in each direction).

| Start | Stop | Updates | Compliance | Stationarity | Max PDE residual | Max NAND gap | Max relative KKT residual | Wall time | Peak RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform, 12 pairs; 0.05 step radius | Line-search failure | 2,133 | 8.508231 | 9.078e−4 | 2.95e−15 | 2.11e−14 | 5.69e−8 | 7:46.38 | 83,272 KiB |
| Uniform, 24 pairs; 0.05 step radius | Line-search failure | 2,893 | 8.508231 | 9.078e−4 | 3.29e−15 | 2.11e−14 | 8.89e−8 | 11:10.58 | 127,940 KiB |
| Uniform, radius 0.1875; 0.05 step | Stalled step | 806 | 7.141939 | 2.934e−3 | 5.83e−15 | 2.07e−14 | 9.33e−8 | 1:49.93 | 83,116 KiB |
| Uniform, radius 0.1875; 0.25 step | Line-search failure | 532 | 7.141939 | 2.934e−3 | 4.69e−15 | 6.93e−14 | 4.79e−10 | 1:22.64 | 83,844 KiB |
| X-striped, 12 pairs; 0.05 step radius | Line-search failure | 2,268 | 8.457667 | 2.549e−3 | 3.86e−15 | 2.82e−14 | 7.57e−8 | 7:10.05 | 125,304 KiB |

All runs satisfy the PDE and independent response checks, but none meets
the stationarity gate. The uniform 24-pair result has effectively the same
compliance and stationarity as the 12-pair result, with more resets and longer
runtime, so the implementation retains 12 pairs. A smaller physical radius
of 0.1875 reaches a lower-compliance point, but both packed step sizes stop at
the same stationarity floor: the normalized Lagrangian-gradient component is
about 1.5e−11 while normalized dual violation is 2.934e−3 with 94 active
bounds. KKT residuals remain below 1e−7, suggesting the next work belongs in
active-bound dual feasibility/globalization rather than larger L-BFGS memory.
The larger 0.25 packed step radius at physical filter 0.25 also failed from x
stripes (stationarity 2.914e−3 at update 2,736). Treat these as filter and
SQP diagnostics, not converged designs. Stationary coarse/fine cases at a
shared positive physical length scale remain necessary for mesh-convergence
evidence.

Archives: [uniform radius 0.25, 12 pairs](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-filter025-uniform-line-search-failure-2133/README.md) · [x-striped radius 0.25](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-filter025-xstripe-line-search-failure-2268/README.md) · [uniform 24-pair tuning run](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-filter025-uniform-lbfgs24-line-search-failure-2893/README.md) · [radius 0.1875 stalled step](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-filter01875-uniform-stalled-step-806/README.md) · [radius 0.1875 line-search failure](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-filter01875-uniform-line-search-failure-532/README.md).

The archived 2,400-update warm-start optimizer trace was reviewed alongside the aggregate KKT totals. Mean active bounds rise from 10.9 during updates 0–99 to 137.8 during updates 1900–1999 and 138.2 during the final 100 updates. The saved trace records nonzero KKT regularization at only updates 2000 and 2300, and 48 Hessian magnitude resets overall. It does not contain per-QP GMRES counts, so these correlations cannot identify what drives the 11.3-iteration mean or the two recovered failures. The new per-QP summary fields can resolve this on a future bounded trajectory. No preconditioner change is justified by this archive alone.

## Limits and archived runs

The optimizer API stays independent of deal.II, while production UMFPACK code
assembles sparse state and KKT blocks. Initial equilibrium and feasibility
restoration reuse sparse UMFPACK factors across load RHS. Large-tier elasticity
SAND now avoids full BFGS storage with the bounded-memory matrix-free path above.
The three 16×8 starts and one 24×12 start establish stationarity feasibility on
two mesh tiers. The refined-mesh result is still a single-start finding; mesh
convergence, broader initialization, and common-large-tier qualification remain
required before making a broader scale claim.

- [Dense 100-update reference](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-radius025-100/)
- [Sparse 100-update run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-100/)
- [Sparse-row 100-update run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-rows-100/)
- [Sparse restoration 16×8 stationary run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-restoration-1000/)
- [Limited-memory matrix-free 16×8 stationary run](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-lbfgs-dynamic-scale-matrix-free-365/)
- [Matched limited-memory direct sparse KKT run](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-lbfgs-dynamic-scale-direct-467/)
- [Limited-memory matrix-free x-striped start](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-lbfgs-x-stripes-matrix-free-380/)
- [Limited-memory matrix-free y-striped start](../docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-lbfgs-y-stripes-matrix-free-439/)
- [Dense 999-update reference](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-radius025-1000/)
- [Sparse converged run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-1000/)
- [Dense warm-start run](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-warmstart/)
- [Sparse warm-start run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-warmstart/)


## Terminal failure diagnostics

A failed matrix-free QP now includes cumulative GMRES iterations, restarts, matrix-vector products, the last true relative residual, Schur setup/apply seconds, and low-rank Schur exact-factor fallbacks across all regularization retries. This retains evidence when an exception prevents per-QP trace output. It does not change the KKT operator, preconditioner, or retry behavior, and no optimizer was restarted for this instrumentation. The existing preconditioner remains the best measured option; a bounded replay with a complete QP snapshot is still needed to compare alternatives.
