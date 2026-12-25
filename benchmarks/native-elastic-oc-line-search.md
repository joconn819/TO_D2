# Native projected elasticity OC line search

The opt-in `optimization.oc_line_search` now supports a generated 2D
cantilever with one compliance load case, fixed projection and material
parameters, and no regularization, regions, response constraints or checkpoint
restart. The default remains false. The heat implementation uses the same
acceptance rule described in the [heat report](native-oc-line-search.md).

The update backtracks along the OC proposal, corrects the dilated volume,
and requires Armijo decrease in eroded compliance. Candidate state solves
are recorded separately. A change-tolerance stop also requires projected
stationarity, complementarity and volume feasibility. Failure to accept a
step after 20 backtracks stops with `line_search_limit`.

## Verification

On the 32×16 RAMP case with beta 8, q 2.4 and volume 0.4, the safeguarded
run stops after 44 updates at compliance 4.01578983566. It uses 59 candidate
solves, has zero accepted objective increases, and reaches an independently
computed projected stationarity residual of 0.009779 against a 0.01 tolerance.
The fixed-step run reaches its 120-update cap, with 47 objective increases,
final change 0.099995 and stationarity 0.021423. Its compliance is
4.01587865940. Both backends pass independent SciPy reassembly within
7e−13 relative. Maximum Serial/CUDA raw-design differences are 7.3e−9
for the safeguard and 3.9e−11 for fixed OC.

The stationarity calculation scales the design gradient by its largest
absolute component and fits a nonnegative volume multiplier. This small
single-load result does not qualify the canonical large cases or constrained
multi-load optimization. The existing large-case stop conditions remain active.

[Archived traces and audits](../docs/assets/data/native-elastic-oc-20261224/)

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 tools/topd2.py run cases/elasticity-projected-ramp-oc-line-search-32x16.json \
  --backend serial --executable build/repo-serial/projection-bin/topd2 \
  --output-dir /tmp/native-elastic-oc
build/reference-venv/bin/python benchmarks/check_elasticity_oc_line_search.py \
  /tmp/native-elastic-oc --output /tmp/native-elastic-audit.json
```

## Bounded 80×40 screen

A separate 80×40 case uses the same fixed parameters and a 120-update
budget. Both backends reach the iteration limit with compliance 3.5932333,
zero objective increases and maximum change 0.1. The independent projected
stationarity residual is 0.35946. Reanalysis agrees within 5e−12 relative.
The search accepts the full proposal in all 120 updates. This screen does
not qualify convergence at the larger resolution. The stopped run was
not extended.

[Serial and CUDA traces](../docs/assets/data/native-elastic-medium-20261224/)
