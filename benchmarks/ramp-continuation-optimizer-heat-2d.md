# Stage 2.C.3: OC versus MMA on 512×256 heat RAMP continuation

This matched CPU screen changes only the optimizer in the 512×256 uniform-square, centered-sink heat continuation: OC versus MMA. Both use thermal compliance, assembled CGJacobi, robust three-field projection (`beta=8`), phase-field regularization (weight `0.08`), on-the-fly filtering, volume `0.4`, move limit `0.1`, and RAMP `q=0→2.4` over 12 updates then held. Both run under the 8 GiB `large_cpu` cap with OMP, deal.II, and Kokkos thread limits pinned to one.

## Results

| Optimizer | Updates / stop reason | Initial → final thermal compliance | Volume | Gray fraction | Final design change | Mean state iterations (range) | Max true residual | Preconditioner apply | Wall time | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MMA | 20 / iteration limit | 42.224153 → 2.398833 | 0.400 | 0.091370 | 0.100 | 1,460.63 (1,378–1,656) | 5.097e-9 | 15.45 s | 140.07 s | 154,234,880 B |
| OC | 20 / iteration limit | 42.224153 → 2.421153 | 0.400 | 0.098877 | 0.100 | 1,484.05 (1,413–1,624) | 5.097e-9 | 15.68 s | 142.53 s | 149,905,408 B |

OC's final objective is 0.93% higher and gray fraction is 0.007507 higher than MMA's. Wall time is 1.8% higher, while peak RSS is 2.8% lower. Both complete 41 state evaluations, meet the same residual tolerance, preserve volume, hit the 0.1 move limit, and stop at the fixed iteration cap. These are fixed-budget results from one run per optimizer, not convergence or topology-quality rankings.

The OC case was rerun with normal output and threshold realization. The optimization-only and normal-output optimization histories are byte-identical. Threshold `0.5` retained 44,406 whole cells; the surface is watertight, consistently oriented, volume-consistent, and has one boundary loop. The archive preserves the original ASCII STL and a binary STL with the same 186,524 triangles for faster website loading. Independent solid-only heat analysis uses 46,632 DoFs and reports thermal compliance `0.1386012`, maximum temperature `0.5907063`, generated heat `0.3387909`, sink heat rate `0.3387909`, free residual `7.83e-12`, and relative heat imbalance `8.24e-12`. The solid response is distinct from the density-field thermal-compliance objective.

## Archive and reproduction

- OC optimization-only case, history, solve trace, timing, and manifest: [`docs/assets/data/scale-option-probes-c3/ramp-continuation-20-oc/heat-2d/optimization-only/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20-oc/heat-2d/optimization-only/).
- Normal-output repeat, density VTU, realized STL, independent heat response, and preview: [`normal-output-realization/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20-oc/heat-2d/normal-output-realization/).
- Matched MMA artifacts: [`ramp-continuation-20/heat-2d/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20/heat-2d/).

Reproduce the optimization-only run with `OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 python3 tools/scale_runner.py run cases/c3-ramp-continuation-20-oc-heat-2d.json --executable build/repo-serial/topd2 --run-id c3-ramp-continuation-20-oc-heat-2d --tier large_cpu --output-cadence optimization_only`.

## Next

This adds a volume-only heat case to the cross-grid OC/MMA comparison. Extend the matched heat optimizer screen to 3D, then return to the open high-cost convergence and repeat gate. Keep the 20-update heat designs labeled fixed-budget.
