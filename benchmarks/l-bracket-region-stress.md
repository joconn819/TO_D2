# Fixed-region stress on refined bracket solids

The sharp reentrant corner produces growing sampled peaks. This study
also measures the mean and RMS von Mises stress over a fixed physical
region of each existing solid. The region excludes y ≥ 0.9 and points
within 0.1 of (0.4, 0.4) or (0.975, 0.4). In 3D the exclusions extend
through the thickness. Coordinates are in the bracket's unit-square
reference domain. The solid is unchanged across subdivisions.

Each Q1 Gauss point has equal cell-volume weight. The reported regional
measure approximates the region boundary by point inclusion. RMS is the
square root of the volume-weighted mean of squared von Mises stress.
The reported quadrature area or volume records the boundary approximation.

| Solid | Subdivision | Mean | RMS | Regional sampled peak |
|---|---:|---:|---:|---:|
| 2D regional, MPa | 1 | 4.9644 | 5.2633 | 8.9944 |
| 2D regional, MPa | 2 | 4.9808 | 5.3310 | 9.2766 |
| 2D regional, MPa | 3 | 4.9941 | 5.3528 | 11.2196 |
| 3D unit load | 1 | 76.6167 | 81.8053 | 161.0426 |
| 3D unit load | 2 | 77.5887 | 83.2774 | 173.4723 |
| 3D unit load | 3 | 77.9256 | 83.7329 | 205.6143 |

The last RMS changes are 0.408% and 0.547%. Regional sampled peaks grow
by 20.9% and 18.5%. The RMS measurements are more stable on these three
meshes. They provide no continuous peak bound or formal convergence proof.
The 2D and 3D loads and materials differ, so the values are not directly
comparable.

[Measurements and resource logs](../docs/assets/data/l-bracket-region-stress-20261221/)
were produced with a 4 GiB address-space cap and a 180-second limit per
3D solve. The largest run used about 625 MiB RSS. Check the archived
measurements with `python3 benchmarks/check_bracket_region_stress.py`.
The source scripts are `l_bracket_material_solid_refinement.py` and
`l_bracket_realized_3d.py`.
