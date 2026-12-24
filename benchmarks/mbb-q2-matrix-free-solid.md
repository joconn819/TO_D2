# Half-MBB matrix-free Q2 solid refinement

An independent NumPy/SciPy matrix-free plane-stress operator reanalyzes
the frozen 606-cell half-MBB mask. Each refinement subdivides the same
physical solid and preserves the horizontal left support, upper-right
vertical roller and lower-left point load. Q2 element matrices use 3×3
Gauss quadrature. Conjugate gradient uses diagonal preconditioning.

| Grid | Active DoFs | Compliance | CG iterations | Free residual | Time |
|---|---:|---:|---:|---:|---:|
| 60×20 | 5,664 | 210.284779 | 1,719 | 8.42e−10 | 0.66 s |
| 120×40 | 21,036 | 214.302444 | 3,398 | 9.25e−10 | 5.02 s |
| 240×80 | 80,868 | 217.316707 | 6,761 | 1.05e−9 | 46.09 s |
| 480×160 | 316,884 | 219.973272 | 13,479 | 1.37e−9 | 362.33 s |
| 960×320 | 1,254,324 | 222.473532 | 26,891 | 2.90e−9 | 3,230.82 s |

The first four levels agree with the archived native direct solves within
1.6e−9 relative. At 960×320 the vertical force imbalance is 1.64e−9 and
peak RSS is 374,112 KiB. The final response rises 1.14% from 480×160 and
is 1.86% above Q1 at 960×320. The point load is singular in the continuum
limit, so the ladder does not establish convergence.

The native Q2 assembled-memory cap remains at level 2, with its separate
level-3 probe. This independent matrix-free solve does not change that cap.
The finest run used one thread, a 4 GiB address-space limit and a 3,600 s
wall limit. [Results and provenance](../docs/assets/data/mbb-q2-matrix-free-solid-20261224/)
include the profile hash and resource trace.

Reproduce with NumPy and SciPy installed:

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 tests/test_mbb_q2_solid_matrix_free.py
timeout 3600 python3 benchmarks/mbb_q2_solid_matrix_free.py \
  --level 4 --output /tmp/mbb-q2-level4.json
```
