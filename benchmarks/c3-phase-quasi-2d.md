# 2D projected phase-field qualification

The fixed-final-parameter cases exercise robust projection, RAMP interpolation,
and phase-field regularization together. They use spectral quasi-Newton OC
with a line search. These are alternative optimization paths for the final
discrete problem. They do not reproduce the historical MMA continuation path.

The elasticity line search now keeps regularization sensitivities in separate
storage. Its projected stationarity check includes the regularization gradient.
Both physics export the raw design for independent reconstruction. The
`TOPD2_OPTIMIZATION_PROGRESS` environment variable enables progress logging.

The 16×8 regression passes on Serial and CUDA. The independent audit reconstructs
the Q1 state, projection, filter transpose, phase-field gradient and volume
constraint from the exported design. The full 512×256 cases require a separate
audit after their numerical stops. The convergence condition combines maximum
design change with projected stationarity and complementarity.

```sh
ulimit -v 4194304
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD/build/reference-venv/lib/python3.14/site-packages"
python3 tools/topd2.py run cases/c3-phase-quasi-heat-2d.json \
  --backend serial --executable "$PWD/build/repo-serial/projection-bin/topd2" \
  --output-dir build/phase-heat --no-realization
build/reference-venv/bin/python benchmarks/check_c3_stress_2d.py \
  cases/c3-phase-quasi-heat-2d.json build/phase-heat/c3-phase-quasi-heat-2d.design.csv \
  build/phase-heat/c3-phase-quasi-heat-2d.optimization.json --output build/phase-heat/audit.json
```

The elasticity case uses the corresponding `elasticity` filenames. Both cases
stop on numerical convergence or a line-search failure without a prescribed
optimization update limit.
