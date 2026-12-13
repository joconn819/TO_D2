# Dense versus sparse UMFPACK KKT factorization for elasticity SAND

The dense equality-SQP adapter now accepts a KKT linear-solver callback. Its
standalone default remains the dense Gaussian-elimination reference. For
elasticity SAND cases whose initial packed KKT size (`variables + equalities`)
exceeds 1,000, production uses a deal.II SparseDirectUMFPACK backend. The
adapter still assembles the dense Hessian and dense KKT matrix, then copies
nonzero entries into a sparse matrix before factorization.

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

## Limits and archived runs

The QP callback keeps the solver header independent of deal.II, while the
production-only adapter uses UMFPACK. It stores the KKT zeros sparsely, but the
BFGS Hessian remains dense, the KKT matrix is assembled densely first, and
selected dense numeric payload remains about 44 MB at this tier. The higher RSS
and lack of matched trajectory parity need further investigation. This is a
factorization-path comparison, not a scalable sparse-SAND implementation.
A structured or limited-memory Hessian and sparse/operator PDE Jacobian are
still needed before pushing beyond the measured dense envelope.

- [Dense 100-update reference](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-radius025-100/)
- [Sparse 100-update run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-100/)
- [Dense 999-update reference](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-radius025-1000/)
- [Sparse converged run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-1000/)
- [Dense warm-start run](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-warmstart/)
- [Sparse warm-start run](../docs/assets/data/sand-elasticity-kkt-factorization/16x8-two-load-sparse-warmstart/)
