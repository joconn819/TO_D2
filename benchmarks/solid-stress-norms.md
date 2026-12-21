# Stress norms on remeshed solids

The independent P1 solid analyses report volume-weighted RMS and fourth-power
von Mises norms in addition to maximum element stress. The norm is
`(sum(element_volume * stress^p) / total_volume)^(1/p)`. In 2D, element
area replaces volume. These are postprocessing diagnostics.

| 2D triangles | RMS | p=4 | Peak |
| ---: | ---: | ---: | ---: |
| 456 | 20.707 | 24.080 | 65.07 |
| 1,834 | 21.340 | 25.196 | 97.05 |
| 7,110 | 21.647 | 26.137 | 138.85 |
| 28,492 | 21.797 | 26.892 | 201.41 |

| 3D tetrahedra | RMS | p=4 | Peak |
| ---: | ---: | ---: | ---: |
| 13,485 | 0.34161 | 0.37294 | 1.02527 |
| 52,527 | 0.34693 | 0.37908 | 1.05222 |

The RMS changes more slowly than the peak in the 2D example. Both norms
still change with refinement. These values provide a separate diagnostic and
do not establish a pointwise stress limit or an optimization constraint.

See the [2D](../docs/assets/data/stress-norms-20261220/2d.json) and
[3D](../docs/assets/data/stress-norms-20261220/3d.json) results. Reproduce
with the commands in [the triangular](remeshed-elasticity.md) and
[tetrahedral](remeshed-volume.md) reports.
