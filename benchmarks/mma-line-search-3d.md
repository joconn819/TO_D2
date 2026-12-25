# 3D MMA line-search pilot

The opt-in `optimization.mma_line_search` checks the full objective
along the MMA proposal with Armijo backtracking. Projected candidates
receive the same volume correction as the original proposal. A changed
material or regularization continuation parameter forces a fresh state
evaluation. The change-tolerance stop additionally requires the projected
stationarity and complementarity checks and completion of continuation.

The 16×8×8 pilot uses the high-cost case's robust projection, RAMP schedule,
phase-field weight and 60-update budget, with a coarser mesh and filter
radius 0.3. The baseline retains the original MMA update.

| Backend | Method | Updates | Stop | Objective | Final change | State solves |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Serial | Baseline | 56 | Change tolerance | 0.27237145 | 0.00641 | 57 |
| Serial | Search | 60 | Iteration limit | 0.27236719 | 0.03775 | 79 |
| CUDA | Baseline | 56 | Change tolerance | 0.27237145 | 0.00646 | 57 |
| CUDA | Search | 60 | Iteration limit | 0.27235733 | 0.01785 | 75 |

Both search runs decrease the objective after the RAMP parameter reaches
2.4. Volume and linear residual checks pass. Neither meets the combined
stopping gate. The search adds state solves and the pilot provides no
evidence to justify restarting the capped 64×32×32 run. No convergence or
performance improvement is claimed.

[Histories and audits](../docs/assets/data/mma-line-search-3d-20261225/)

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
export HWLOC_COMPONENTS=-gl
for method in baseline line-search; do
  python3 tools/topd2.py run "cases/c3-mma-$method-3d-pilot.json" \
    --backend serial --executable build/repo-serial/projection-bin/topd2 \
    --output-dir "/tmp/mma-$method" --no-realization
done
python3 benchmarks/check_mma_line_search_3d.py /tmp/mma-baseline \
  /tmp/mma-line-search --output /tmp/mma-audit.json
```
