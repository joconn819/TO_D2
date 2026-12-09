# Stage 2.C.3: matched CGSSOR continuation on 3D elasticity

This compares two 20-update CPU runs of the same 64×32×32 elasticity cantilever RAMP continuation. The sole case change is the iterative solver: assembled CGJacobi versus assembled CGSSOR. Both use MMA, robust three-field projection (`beta=8`), phase-field regularization (weight `0.08`), on-the-fly filtering, volume `0.4`, move limit `0.1`, and RAMP `q=0→2.4` over 12 updates. Both were run separately under the `large_cpu` 8 GiB address-space cap with `OMP_NUM_THREADS=1`, `DEAL_II_NUM_THREADS=1`, and `KOKKOS_NUM_THREADS=1`; GNU time confirms the CGSSOR process averaged 99% CPU.

## Results

| Solver | Updates / stop reason | Initial → final objective | Volume | Gray fraction | Design change | Mean state iterations (range) | Max true residual | Preconditioner setup / apply | Wall time | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CGJacobi | 20 / iteration limit | 1.870715 → 0.248502 | 0.400 | 0.169189 | 0.100 | 447.10 (396–531) | 9.888e-9 | 0.00021 / 15.03 s | 755.53 s | 419,549,184 B |
| CGSSOR | 20 / iteration limit | 1.870715 → 0.248502 | 0.400 | 0.169189 | 0.100 | 284.56 (216–349) | 9.933e-9 | 0.137 / 177.73 s | 852.76 s | 419,569,664 B |

Across 21 history entries, maximum compliance difference is `4.72e-10`; volume differs by at most `2.42e-14`, and maximum-change and gray-fraction histories are identical. Both preserve the target volume and pass all recomputed residual checks. CGSSOR reduces state iterations by 36.4% but increases total wall time by 12.9% and cumulative preconditioner-apply time substantially. Peak RSS differs by only 20,480 B. For this case, fewer Krylov iterations did not produce a faster solve; these measurements are one matched run per solver and do not establish a universal ranking.

Both designs remain fixed-budget results: each reaches 20 updates with maximum design change 0.1, so neither meets a positive convergence tolerance. The solver switch does not address the move-limit sensitivity diagnosed separately in [`move-limit-sensitivity-c3.md`](move-limit-sensitivity-c3.md).

## Archive and reproduction

The exact input, scale manifest, history, solve trace, timing, application logs, and GNU time output are in [`docs/assets/data/scale-option-probes-c3/ramp-continuation-20-cgssor/elasticity-3d/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20-cgssor/elasticity-3d/). The matched CGJacobi run is archived in [`ramp-continuation-20/elasticity-3d/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20/elasticity-3d/).

Reproduce using:

```sh
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tools/scale_runner.py run \
  cases/c3-ramp-continuation-20-mma-elasticity-3d-cgssor.json \
  --executable build/repo-serial/topd2 \
  --run-id c3-ramp-continuation-20-mma-elasticity-3d-cgssor \
  --tier large_cpu --output-cadence optimization_only
```

## Next

This qualifies a second solver path on the large RAMP stack, with a clear iteration/runtime tradeoff. Continue C3 with matched optimizer/material cases on high-cost grids. For C4, select an actual convergence criterion/update policy and demonstrate it on a routine case before repeating a high-cost case; the current `max_design_change` stopping rule remains move-limit-bound in the 3D MMA cases.
