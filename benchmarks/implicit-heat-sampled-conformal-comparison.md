# Sampled-contour conformal reanalysis of nested cut-heat designs

## Scope

This fixed-density comparison reanalyzes the two 129×113 physical-density
fields on one conformal domain built from the sampled level-set contour preview.
The fields are the independently optimized uniform-start field and the
65×57-transferred-start field. The conformal boundary is the same ordered
straight-segment polygon for both fields and all refinement levels. A globally
refined fan triangulation preserves that polygon exactly, and both fields use
the same P1 simplex discretization and order-four simplex quadrature at each
level. No design optimization is run.

The cut reference is recomputed with the production sampled cut solver using
the same physical-density field. It integrates the bilinear level-set domain
with nonmatching quadrature, symmetric Nitsche boundary terms, and ghost
penalty stabilization. The conformal solve instead imposes homogeneous
Dirichlet data strongly on the straight polygon boundary. The polygon is the
shared conformal geometry for the two fields; it is not identical to the
bilinear cut geometry or its boundary operator.

## Results

The contour preview contains 234 segments and one closed convex component. Its
shoelace area is 0.968934268888; the cut solver's quadrature area is
0.968980963985, a relative difference of 0.004819%. The refined conformal mesh
area agrees with the polygon area to roundoff.

| Field | Level | DoFs | Compliance, conformal | Compliance, cut | Relative response gap | State RMS vs cut | State RMS vs prior rung | Heat-balance error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Uniform | 4 | 31,825 | 3.03212691 | 3.04844136 | 0.535% | 0.01604 | 0.03969 | 2.97% |
| Uniform | 5 | 123,553 | 3.05839129 | 3.04844136 | 0.325% | 0.00516 | 0.01184 | 1.70% |
| Transferred | 4 | 31,825 | 3.06621547 | 3.07994612 | 0.446% | 0.01810 | 0.04473 | 3.33% |
| Transferred | 5 | 123,553 | 3.09383546 | 3.07994612 | 0.449% | 0.00662 | 0.01363 | 1.83% |

At level 5, both conformal density-volume fractions are 0.399996 to the shown
precision. Relative algebraic residuals are 9.41e−12 (uniform) and 6.67e−12
(transferred). On the common sample points, the uniform and transferred
conformal states differ by RMS 0.35870, reflecting their distinct physical
density fields rather than a mesh difference.

The sampled-state and response differences decrease from level 4 to level 5,
but the remaining state change between those rungs is not negligible. The
heat-balance check also remains at 1.7–1.8% at the finest level. These data
establish a much closer, geometry-matched reference for the two optimized
fields; they do not establish conformal convergence, eliminate the cut versus
strong-Dirichlet/Nitsche operator difference, or provide a general error bound.

The complete six-level ladder, both field comparisons, command output, and
resource record are in
[`docs/assets/data/implicit-heat-conformal-sampled-contour/`](../docs/assets/data/implicit-heat-conformal-sampled-contour/).
The finest solve used 312,992 KiB peak RSS; the complete two-field comparison
took 3.53 s under the repository's 4 GiB virtual-memory cap.

## Reproduction

Build the standalone comparison utility serially, then run it against the two
archived 129×113 designs:

```sh
python3 tools/cmake_build.py build/repo-serial \
  --target implicit_heat_sampled_conformal_comparison --parallel 1
ulimit -v 4194304
/usr/bin/time -v build/repo-serial/implicit_heat_sampled_conformal_comparison \
  docs/assets/data/implicit-heat-nand-refinement-129x113 \
  docs/assets/data/implicit-heat-nand-refinement-129x113-from-65x57 \
  comparison.csv
```

The implementation is [`implicit_heat_sampled_conformal_comparison.cc`](implicit_heat_sampled_conformal_comparison.cc), with the polygon mesh solve in [`ConformalSampledHeat2D.cc`](../Models/ConformalSampledHeat2D.cc).
