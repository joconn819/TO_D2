# Constrained MMA replay and optimizer preflight

The [optimizer registry](optimizer-capabilities.md) describes the seven
native methods, including their design bounds, required derivatives,
constraint kinds and counts, subproblem solvers and formulations.
The compiled CLI now counts one volume inequality plus the actual
response list. Previously this preflight always requested one inequality.
Model-specific restrictions still apply. In particular, an entry for
principal stress in the MMA registry does not enable that response on
a generated cantilever.

## What changed in the dual solve

For a trial multiplier the candidate still depends on all multipliers.
During the search along coordinate j, only residual j determines the
next bracket. Computing the other residuals at each trial wasted one
device reduction per extra constraint. The solver now evaluates all
residuals together at the end of each sweep and checks primal feasibility
and complementarity at that same point. Bisection also stops when the
floating-point midpoint equals a bracket endpoint. The previous 128
bisections, 160 sweeps, move limits, and 2e−8 tolerance remain caps
and gates. A three-variable coupled regression has the known first
solution (0.55, 0.55, 0.55) and requires more than one sweep.

## Checks against the original runs

For each backend the checker compares the previous [load selection
runs](elasticity-load-scopes.md) and [separate clamp runs](native-ab.md)
against their replays. It checks the case, byte equality of the iteration,
response and linear solve CSV files, equality of the parsed optimization
summary, and exact equality of decoded VTU densities. Run-dependent VTU
headers and JSON member order can differ. The three rejected moves must
still fail with the original reason and leave no completed summary. This
comparison holds the backend fixed. The previously recorded discrepancies
between backends and the adverse stress violations remain.

## Measured cost

Each backend reproduced all 17 completed cases exactly by the criteria
above and rejected the same three moves. The table compares 80 updates
of three 32-variable cases. Timings are one observation per configuration
in seconds. Wall time includes the case runner. Optimizer time is the
synchronized update timer inside it.

| Case | Backend | Wall before | Wall after | Update before | Update after |
| --- | --- | ---: | ---: | ---: | ---: |
| A/B | Serial | 1.88 | 0.63 | 1.458 | 0.226 |
| A/B | CUDA | 41.94 | 6.30 | 41.181 | 5.709 |
| Worst-case bounds | Serial | 4.89 | 1.11 | 4.388 | 0.662 |
| Worst-case bounds | CUDA | 138.89 | 17.81 | 137.983 | 17.175 |
| Named bounds | Serial | 1.05 | 0.50 | 0.589 | 0.088 |
| Named bounds | CUDA | 19.15 | 2.88 | 18.312 | 2.278 |

These tiny designs expose the cost of repeated synchronized reductions.
The assembled direct FE solves run on the host in both configurations.
Serial remains faster than CUDA on all three cases. Timings can vary
with host load and do not predict speedups for larger meshes.

[Serial replay](../docs/assets/data/mma-replay-20261222/serial.json)
and [CUDA replay](../docs/assets/data/mma-replay-20261222/cuda.json)
include wall, optimizer and peak process memory measurements.

## Bracket and SQP controls

The following runs compare executables immediately before and after
this change. Each passed independent stress reanalysis on the specified
region and every iterate met the volume and stress tolerances. The
[Serial controls](../docs/assets/data/mma-replay-20261222/serial-brackets.json)
reproduced both histories and density files byte for byte. The
[CUDA controls](../docs/assets/data/mma-replay-20261222/cuda-brackets.json)
failed exact replay. The checker returns a failure after writing the gaps.

| Grid and update count | Build and state solve | Wall seconds before → after | Peak after / bound | Max density gap |
| --- | --- | ---: | ---: | ---: |
| 20², 100 | Serial direct | 2.17 → 1.69 | 31.6181 / 32.7189 | 0 |
| 20², 100 | CUDA build, host direct | 6.39 → 2.65 | 31.6182 / 32.7189 | 1.72e−6 |
| 20²×2, 40 | Serial direct | 18.47 → 17.92 | 173.3208 / 174.2395 | 0 |
| 20²×2, 40 | CUDA matrix-free | 49.55 → 49.07 | 173.2534 / 174.2395 | 0.00641 |

A [repeat with the previous CUDA executable](../docs/assets/data/mma-replay-20261222/cuda-repeat.json)
alone changes densities by up to 1.88e−6 in 2D and 0.00165 in 3D.
In 3D the initial state residual differs even before MMA is called.
The old-to-new 3D difference is larger than this two-run control.
These observations establish variability and leave its sources and
magnitude open. The older December 16 direct 3D archive differs from
both current Serial runs from update 7 onward. The identical paired
runs above isolate this change. The [raw archive](../docs/assets/data/mma-replay-20261222/runs.tar.gz)
contains the new cantilever histories and both versions of the bracket runs.

The [CPU heat SQP control](../docs/assets/data/mma-replay-20261222/heat-sqp-builds.json)
passes its pinned 536-step regression on the Serial build. In the
CUDA-enabled executable, also using the Serial backend, it stops after
679 steps at 10.61933 instead of 10.11305. Replaying the pre-change
CUDA build gives the identical 679-step CSV. Both report projected
stationarity below 1e−6. Separate Q1 reassembly agrees with the two
objectives to 6.1e−8 absolute and heat imbalance stays below 4e−15.
The build-dependent objective discrepancy remains unresolved. The
original exact regression is unchanged.

## Reproduction

Use a 4 GiB address-space cap with one thread per library. Run the
commands serially on a host with the configured toolkit and reference
Python environment. Set the CUDA runtime library path for that host.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
python3 tools/generate_optimizer_capabilities.py --check
python3 tools/render_optimizer_capabilities.py --check
mkdir -p /tmp/before/{ab,scopes}
tar -xf docs/assets/data/elasticity-load-scopes-20261222/runs.tar.gz -C /tmp/before/scopes
tar -xf docs/assets/data/native-ab-20261222/runs.tar.gz -C /tmp/before/ab
for b in serial cuda; do
  d=/tmp/after-$b
  python3 tools/cmake_build.py build/repo-$b --target topd2 --parallel 1
  python3 tests/test_app_mesh_budget.py build/repo-$b/projection-bin/topd2
  build/reference-venv/bin/python benchmarks/check_native_ab.py "$d/ab" --run "$b"
  python3 benchmarks/run_elasticity_load_scopes.py "$d/scopes" --backend "$b"
  build/reference-venv/bin/python benchmarks/check_elasticity_load_scopes.py "$d/scopes"
  build/reference-venv/bin/python benchmarks/check_mma_dual_replay.py /tmp/before "$d" "$b"
  build/reference-venv/bin/python benchmarks/replay_mma_brackets.py "$d" "$b"
done
```

For the bracket control, save each backend's executable at commit
`32e45623` before rebuilding. Run the same bracket script with
`/tmp/baseline-$b "$b" --executable /tmp/pre-d1-$b` as its arguments.
Then supply `"/tmp/after-$b" "$b" --compare-before "/tmp/baseline-$b"`
to compare histories and densities, and independently reassemble the
two designs. The assembled 3D case requires Serial. The CUDA control
uses the portable CG-Jacobi state and adjoint on the same 20×20×2
mesh with the same conservative constraint. The 3D design update
uses Kokkos Serial on both runs. These are fixed-budget regressions.
The 60×60×6 time stop remains in force.
