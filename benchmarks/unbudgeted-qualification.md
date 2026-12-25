# Qualification without a fixed run budget

The December 25 run-budget override applies to further qualification work.
Earlier capped runs remain archived as historical evidence. Memory limits
and numerical stopping tests remain in force.

## 3D spectral elasticity

The [convergence case](../cases/c3-projected-spectral-convergence-3d.json)
accepts `optimization.iterations: "until-converged"` for 3D spectral
elasticity with a positive change tolerance. The spectral optimizer also
checks projected stationarity and volume before stopping. The saved
half-move field was resumed with a 0.1 move limit on Serial. It stopped
after 39 additional updates. The final maximum design change is 0.0046821,
stationarity is 0.0099041, and volume is 0.4000000. Independent Q1
reassembly agrees on the objective within 3.94e-13 relative and gives
a state residual of 9.48e-11. This is a transferred run, with the cost
of the earlier coarse and half-move runs additional.

[Audit](../docs/assets/data/unbudgeted-qualification-20261225/spectral-audit.json)
· [Summary](../docs/assets/data/unbudgeted-qualification-20261225/spectral-summary.json)
· [History](../docs/assets/data/unbudgeted-qualification-20261225/spectral-history.csv.gz)
· [Timing](../docs/assets/data/unbudgeted-qualification-20261225/spectral-timing.json)

To reproduce the resumed run, use the saved seed and set the case's
`initial_design_file` to the relative seed path. The checked-in case
instead starts from the coarse transfer for a single uninterrupted run.

```sh
ulimit -v 4194304
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
D=docs/assets/data/unbudgeted-qualification-20261225
mkdir -p /tmp/spectral-resume
gzip -dc "$D/spectral-seed.json.gz" > /tmp/spectral-resume/seed.json
python3 - <<'PYCASE'
import json
from pathlib import Path
case = json.loads(Path("cases/c3-projected-spectral-convergence-3d.json").read_text())
case["optimization"]["initial_design_file"] = "seed.json"
Path("/tmp/spectral-resume/case.json").write_text(json.dumps(case))
PYCASE
python3 tools/topd2.py run /tmp/spectral-resume/case.json --backend serial --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/spectral-resume/output --no-realization
P=/tmp/spectral-resume/output/c3-projected-spectral-convergence-3d
build/reference-venv/bin/python benchmarks/check_scaled_mma_3d_kkt.py /tmp/spectral-resume/case.json "$P.design.csv" "$P.optimization.json"
```

## Plain CG

The [single-update probe](../cases/c3-plain-cg-convergence-probe-2d.json)
allows a numerical solver guard of 1,000,000 iterations. Its initial
solve takes 2,611 iterations and its updated-design solve takes 6,166.
The recomputed residuals are 4.98e-9 and 5.0025e-9 against a requested
5e-9. The latter is slightly above the requested tolerance. This probe
resolves the former 3,000-iteration failure for this field, with the
reported residual discrepancy retained.

[Solver trace](../docs/assets/data/unbudgeted-qualification-20261225/c3-plain-cg-convergence-probe-2d.linear-solves.csv)

The [matched 20-update workload](../cases/c3-plain-cg-matched-2d.json)
also completes with the larger solver guard. Across 23 recorded solves,
the maximum count is 31,251 and the maximum recomputed residual is
5.2630e-9. Final compliance is 3.0202 at volume 0.4. The recomputed
residual exceeds the requested 5e-9 on some solves, so strict residual
qualification remains open. The 20 updates preserve the original
comparison workload.

[Matched solver trace](../docs/assets/data/unbudgeted-qualification-20261225/c3-plain-cg-matched-2d.linear-solves.csv)


## Source bracket

Local descent now defaults to no evaluation cap. An optional
`--max-evaluations` reproduces bounded screens. Starting from the earlier
best field, trust-region descent stops for lack of feasible descent at
38 evaluations and volume 0.27093024. Its projected stationarity is
0.75518. A subsequent linearized descent stops at 91 evaluations and
volume 0.27084801. Independent state reassembly agrees within 9.77e-12
relative, and both original constraints are feasible. Its derivative
audit exceeds the 2e-5 threshold, so its stationarity remains unqualified.
The source padding convention also remains unverified.

[Trust field](../docs/assets/data/unbudgeted-qualification-20261225/source-trust.json)
· [Trust KKT](../docs/assets/data/unbudgeted-qualification-20261225/source-trust-kkt.json)
· [Linear field](../docs/assets/data/unbudgeted-qualification-20261225/source-linear.json)
· [Linear state audit](../docs/assets/data/unbudgeted-qualification-20261225/source-linear-audit.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
$PY benchmarks/rutsch_source_local_descent.py docs/assets/data/rutsch-source-exact-20261225/source-local-slsqp-active.json --padding active --correction --trust-region --output /tmp/source-trust.json
$PY benchmarks/rutsch_source_local_descent.py /tmp/source-trust.json --padding active --correction --output /tmp/source-linear.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/source-linear.json
```
