# Stage 2.C.3: OC versus MMA on 40×40×40 heat RAMP continuation

This matched CPU Serial screen changes only the optimizer for a 40×40×40 uniform-cube volume-to-sink heat case. Both methods use matrix-free CGJacobi, thermal compliance, robust three-field projection (`beta=8`), phase-field regularization (weight `0.08`), on-the-fly filtering, volume `0.4`, move limit `0.1`, and RAMP `q=0→2.4` over 12 updates followed by eight updates at `q=2.4`. The full `x_min` face is the sink. Thread counts were pinned to one and each run was under the 8 GiB `large_cpu` cap.

## Results

| Optimizer | Updates / stop reason | Initial → final thermal compliance | Volume | Gray fraction | Final design change | Mean state iterations (range) | Maximum true residual | Preconditioner apply | Wall time | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MMA | 20 / iteration limit | 12.131793 → 4.162085 | 0.400 | 0.2555 | 0.100 | 94.78 (40–109) | 9.894e-9 | — | 439.91 s | 129,323,008 B |
| OC | 20 / iteration limit | 12.131793 → 3.296384 | 0.400 | 0.2055 | 0.100 | 100.39 (40–113) | 9.869e-9 | 0.283 s | 444.90 s | 164,970,496 B |

OC's final thermal-compliance objective is 20.8% lower and its gray fraction is 0.0500 lower in this one matched pair. It takes about 1.1% longer and peaks about 27.6% higher in RSS. Both preserve the target volume, meet the linear-solve residual tolerance, reach the move limit, and stop at the fixed iteration cap. The objective histories diverge during continuation; these fixed-budget results do not establish convergence or rank topology quality.

The OC normal-output repeat produced the same optimization history as its optimization-only run. Threshold `0.5` retained 18,196 cells; the sink attachment added 1,100 cells, for 19,296 realized voxels. The STL has 23,616 triangles and passed watertightness, orientation, vertex-manifold, and volume-consistency checks (relative volume error `2.25e-14`). Independent solid-only heat analysis uses 25,488 DoFs and reports thermal compliance `0.07009228`, maximum temperature `0.3919657`, generated heat `0.3015000000`, sink heat rate `0.3015000000`, free residual `1.62e-11`, and relative heat imbalance `7.28e-13`. This solid response is distinct from the density-field objective.

## Archive and reproduction

- OC normal-output realization, density VTU, ASCII and binary STL, independent response, and preview: [`docs/assets/data/scale-option-probes-c3/ramp-continuation-20-oc/heat-3d/normal-output-realization/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20-oc/heat-3d/normal-output-realization/).
- Matched MMA artifacts: [`docs/assets/data/scale-option-probes-c3/ramp-continuation-20/heat-3d/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20/heat-3d/).
- Case input: [`cases/c3-ramp-continuation-20-oc-heat-3d-realize.json`](../cases/c3-ramp-continuation-20-oc-heat-3d-realize.json).

Reproduce with `OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 python3 tools/scale_runner.py run cases/c3-ramp-continuation-20-oc-heat-3d-realize.json --executable build/repo-serial/topd2 --run-id c3-ramp-continuation-20-oc-heat-3d-realize --tier large_cpu`.

## Next

The matched OC/MMA RAMP screen now covers elasticity and heat in both 2D and 3D. Keep these 20-update cases labeled fixed-budget. Next return to high-cost convergence and repeat coverage; the 64×32×32 elasticity case remains move-bound at its 60-update cap.
