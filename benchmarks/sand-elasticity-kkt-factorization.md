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
6.65e−7 at 58 updates). The full BFGS Hessian remains dense.

## Limits and archived runs

The sparse KKT adapter keeps the optimizer header independent of deal.II, while
the production-only UMFPACK implementation assembles sparse constraint blocks
directly. Initial equilibrium and feasibility restoration now use sparse UMFPACK
state solves with shared factorization across load RHS. The full BFGS Hessian
remains dense, and these results do not yet qualify larger meshes. A structured
or limited-memory Hessian plus mesh-refinement and initialization evidence are
still needed before claiming scalable sparse SAND.

- [Dense 100-update reference](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-radius025-100/)
- [Sparse 100-update run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-100/)
- [Sparse-row 100-update run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-rows-100/)
- [Sparse restoration 16×8 stationary run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-restoration-1000/)
- [Dense 999-update reference](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-radius025-1000/)
- [Sparse converged run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-1000/)
- [Dense warm-start run](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-warmstart/)
- [Sparse warm-start run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-warmstart/)
