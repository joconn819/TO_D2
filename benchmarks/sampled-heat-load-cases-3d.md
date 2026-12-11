# Per-load sampled heat sources on a 3D generated mesh

## Scope

This case extends independent sampled source fields per heat load case from 2D to 3D generated meshes. The 2×2×2 volume-to-sink fixture gives `left-hot` and `right-hot` different 3D CSV stacks, applies a centered sink patch on the x-min face, and combines thermal-compliance responses with equal weights. It is a small integration case, not a topology-quality or convergence benchmark.

## Results

Serial and CUDA CTest runs both completed one OC update under separate 4 GiB process caps. Each run archived the two source CSVs and reported distinct responses.

| Quantity | Serial | CUDA |
| --- | ---: | ---: |
| Initial weighted objective | 32.97740191419915 | 32.97740191419915 |
| Final weighted objective | 27.145803797424215 | 27.145803797424204 |
| `left-hot` final response | 24.98476977617128 | 24.98476977617127 |
| `right-hot` final response | 29.30683781867715 | 29.30683781867715 |
| Volume fraction | 0.5 | 0.5 |

The maximum objective discrepancy is 1.1e−14; maximum per-load response discrepancy is 1.1e−14. Both use 27 optimization DoFs. The fixed one-iteration limit means these numbers verify input resolution, distinct load responses, archive behavior, and backend parity only.

## Verification and reproduction

`python3 -m unittest tests.test_case_config tests.test_topd2_runner` passed 145 tests. Focused CTest passed 2/2 Serial checks and 4/4 CUDA-build checks, including Serial/CUDA output parity. All runtime tests are `RUN_SERIAL` and capped at 4,096 MiB.

Run with `python3 tools/topd2.py run cases/heat-sampled-load-cases-3d.json --executable build/repo-serial/topd2 --output-dir build/heat-sampled-load-cases-3d-serial`. CUDA uses `--backend cuda` with the CUDA-built executable. Complete records and inputs are archived under [`docs/assets/data/heat-sampled-load-cases-3d/`](../docs/assets/data/heat-sampled-load-cases-3d/).
