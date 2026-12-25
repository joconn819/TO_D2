# Native projected heat OC line search

Set `optimization.oc_line_search` to true for 2D generated heat compliance
with OC, fixed projection and material parameters, no regularization, domain
regions or response constraints. The default is false. Checkpointing and
fixed-density reference mode are unsupported with this option.

The native update backtracks along the OC proposal, restores the dilated
volume, and accepts an Armijo decrease in eroded compliance. Each candidate
state solve is recorded in the linear-solve trace. After 20 unsuccessful
backtracks the run stops with `line_search_limit`. A change-tolerance stop
also requires projected stationarity, complementarity and volume feasibility.
The stationarity calculation scales the objective gradient by its current
maximum absolute component and fits the nonnegative volume multiplier.

## Verification

On a 16×16 robust-projection RAMP heat case, 120 fixed OC updates give
compliance 2.406869, 31 objective increases and maximum final change 0.1.
The line search gives 2.396258, zero increases and change 0.04999, using
162 candidate solves. Both reach the update limit. The independent projected
stationarity residual is 0.04448 for the line search, above the 0.01 change
tolerance. A separate 0.06 tolerance check stops at update 74 with residual
0.05866. Serial and CUDA agree on both stop outcomes. Independent Q1
reassembly matches the final responses to 1e−14 relative.

The pilot omits phase-field regularization. The canonical 512×256
qualification cases remain open and their existing stops remain in force.

[Fixed audit](../docs/assets/data/native-oc-line-search-20261224/fixed-audit.json)
· [Serial audit](../docs/assets/data/native-oc-line-search-20261224/serial-audit.json)
· [CUDA audit](../docs/assets/data/native-oc-line-search-20261224/cuda-audit.json)
· [Stop audit](../docs/assets/data/native-oc-line-search-20261224/stop-serial-audit.json)

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 tools/topd2.py run cases/heat-projected-ramp-oc-line-search-16.json \
  --backend serial --executable build/repo-serial/projection-bin/topd2 \
  --output-dir /tmp/native-oc-search
build/reference-venv/bin/python benchmarks/check_native_oc_line_search.py \
  /tmp/native-oc-search --output /tmp/native-oc-audit.json
```
