# Generated 3D elasticity domain regions

This report records the generated 3D NAND cantilever role-map smoke case. It checks fixed and keep-out density roles, active-only design variables and volume accounting, and CPU/CUDA execution. It is an integration check, not a refined-model verification or convergence study.

## Reproduction

Run the case through the standard runner:

```sh
python3 tools/topd2.py run cases/elasticity-domain-regions-3d.json --executable build/repo-serial/topd2 --backend serial --output-dir /tmp/elasticity-domain-regions-3d-serial --no-realization
```

For CUDA, use the CUDA-enabled `topd2` build and pass `--backend cuda`. CTest runs both backends sequentially, with each optimization process capped at 4 GiB.

## Case and results

The case uses a 6×4×3 box with 420 displacement DoFs, one cantilever load patch centered on the right face, OC, two-field density filtering, a target design-domain volume fraction of 0.4, and three updates. The fixed-solid web occupies 12 cells. The keep-out occupies one cell. The remaining 59 cells are active design variables. Passive boxes avoid both the clamped face and cells touched by the load patch.

| Backend | Initial compliance | Final compliance | Design-domain volume |
| --- | ---: | ---: | ---: |
| CPU Serial | 0.56342346586787873 | 0.50912800218750331 | 0.40000000000000002 |
| CUDA | 0.56342346586788938 | 0.50912800218750176 | 0.40000000000000002 |

Output checks confirm fixed-solid density 1, keep-out density 0.001, active-cell mean density 0.4, and the archived z/y/x role map. CPU and CUDA histories agree within floating-point roundoff.

## Supported boundary

This first 3D elasticity role slice supports generated NAND cantilever compliance with OC or MMA, a single load case, and two-field density filtering. Bounds are physical axis-aligned intervals in the generated `[0,2] × [0,1] × [0,1]` box and must align to cell faces. Regions may not make clamped or loaded face cells passive. The runner records `dimensions_xyz`, `origin_xyz`, `cell_spacing_xyz`, and `layers_zyx_run_length_encoded` in the role-map artifact.

Projection, regularization, one-field sensitivity filtering, multiple load cases, and BESO are not supported with 3D roles. The density-weighted BESO filter remains unchanged. Imported-mesh physical groups, material IDs, refinement transfer, and STL realization of passive roles remain roadmap work.

