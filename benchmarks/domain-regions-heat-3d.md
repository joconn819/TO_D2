# Generated 3D heat domain regions

This report records the generated 3D NAND heat volume-to-sink role-map smoke case. It checks that the optimizer, filter, runner archive, and CPU/CUDA paths agree for fixed and designable cells. It is an integration check, not a convergence or topology-quality study.

## Reproduction

Run the case through the standard runner:

```sh
python3 tools/topd2.py run cases/heat-domain-regions-3d.json --executable build/repo-serial/topd2 --backend serial --output-dir /tmp/heat-domain-regions-3d-serial --no-realization
```

For CUDA, use the CUDA-enabled `topd2` build and pass `--backend cuda`. The checked-in CTest entries run both backends sequentially, with each optimization process capped at 4 GiB.

## Case and results

The case uses a 6×4×3 generated box, 72 cells, OC, two-field density filtering, a target design-domain volume fraction of 0.4, and three updates. The named fixed-solid web occupies 12 cells. The keep-out occupies one cell. The remaining 59 cells are active design variables.

| Backend | Initial thermal compliance | Final thermal compliance | Design-domain volume |
| --- | ---: | ---: | ---: |
| CPU Serial | 4.0132823952059784 | 2.7889334941643726 | 0.40000000000000008 |
| CUDA | 4.0132823952059775 | 2.78893349416437 | 0.40000000000000008 |

The objective histories agree to floating-point roundoff. Output checks confirm fixed-solid density 1, keep-out density 0.001, active-cell mean density 0.4, and a z/y/x role-map archive with the expected cell counts.

## Supported boundary

This first 3D role slice supports generated-box NAND heat volume-to-sink with OC or MMA and two-field density filtering. Bounds are specified as physical axis-aligned intervals in the generated unit box and must align to cell faces. The runner records `dimensions_xyz`, `origin_xyz`, `cell_spacing_xyz`, and `layers_zyx_run_length_encoded` in the role-map artifact.

Projection, regularization, one-field sensitivity filtering, response constraints, and BESO are rejected when 3D roles are selected. BESO's existing density-weighted filter path is unchanged. Imported-mesh physical groups, 3D elasticity roles, refinement transfer, and STL realization of passive roles remain roadmap work.

