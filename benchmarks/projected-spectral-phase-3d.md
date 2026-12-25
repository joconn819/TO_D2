# Projected spectral search with phase-field regularization in 3D

The optional 3D OC search supports fixed robust projection, fixed RAMP q=2.4
and phase-field regularization. It evaluates the full objective, restores
dilated volume during backtracking, and refreshes the volume gradient for
the projected stationarity estimate. Continuation, multiple loads and
additional constraints are outside this search contract. The default path
is unchanged.

## Results

The 16×8×8 spectral pilot stops at update 59 with stationarity 0.00625.
Serial and CUDA agree within 2.13e−7 in raw design values. The independent
audit reconstructs the objective and volume. The quasi-Newton pilot with
a spectral fallback reaches the 60-update cap at stationarity 0.05839.
A spectral pilot with move limit 0.03 reaches 0.10200 at the same cap.

| 64×32×32 run | Objective | Stationarity | Final change |
| --- | ---: | ---: | ---: |
| Scaled MMA, transferred | 0.28681110 | 0.03375 | 0.1 |
| Scaled MMA with line search, transferred | 0.28680493 | 0.11388 | 0.1 |
| Spectral, transferred from scaled MMA | 0.28662898 | 0.03244 | 0.01250 |
| Spectral, transferred from spectral | 0.28652809 | 0.02708 | 0.01980 |

All four reach their 60-update cap. The spectral objective and volume agree
with independent assembly to 6.38e−13 relative and 1.43e−13 absolute.
The independent state residual is 9.35e−11. The spectral-to-spectral transfer has independent objective error 4.32e−13,
volume error 1.09e−14 and state residual 9.21e−11. None meets both the 0.01
stationarity and change gates. These transferred runs include a separate
coarse solve and hold the final material parameter fixed. Their costs and
initialization differ from the uniform continuation control.

[Independent audits and compressed designs](../docs/assets/data/scaled-mma-kkt-20261225/)
include the negative pilot results. The independent checker can be rerun
on the archived raw field and summary.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=docs/assets/data/scaled-mma-kkt-20261225
build/reference-venv/bin/python benchmarks/check_scaled_mma_3d_kkt.py \
  cases/c3-projected-spectral-phase-3d-warm.json \
  "$D/projected-spectral-warm.design.csv.gz" "$D/projected-spectral-warm-summary.json"
```

The spectral-to-spectral run uses `cases/c3-projected-spectral-phase-3d-coarse.json`
and `cases/initial-designs/coarse-spectral-to-fine-3d.json`. Its independently
audited field and history are archived as `projected-transfer.*`.

## Half-move transfer screen

The [half-move case](../cases/c3-projected-spectral-half-move-3d.json) starts
from the same coarse spectral transfer as the preceding fine run. It uses
a 0.05 move limit for the same 60-update cap. The final objective is
0.28656611, maximum change is 0.03552, and independent projected stationarity
is 0.05626. The 0.1 move run gave 0.28652809, 0.01980 and 0.02708,
respectively. Both miss the 0.01 gates. The half-move run offers no
qualification improvement. Its independent objective error is 5.82e−13
relative and state residual is 9.85e−11.

[Audit](../docs/assets/data/c3-spectral-half-move-20261225/audit.json)
· [Raw design](../docs/assets/data/c3-spectral-half-move-20261225/design.csv.gz)
· [History](../docs/assets/data/c3-spectral-half-move-20261225/history.csv.gz)

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 HWLOC_COMPONENTS=-gl
python3 tools/topd2.py run cases/c3-projected-spectral-half-move-3d.json --backend serial --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/half-move --no-realization
build/reference-venv/bin/python benchmarks/check_scaled_mma_3d_kkt.py cases/c3-projected-spectral-half-move-3d.json /tmp/half-move/c3-projected-spectral-half-move-3d.design.csv /tmp/half-move/c3-projected-spectral-half-move-3d.optimization.json
```
