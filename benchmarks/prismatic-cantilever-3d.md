# Prismatic cantilever in 3D

This internal reference uses a 2×1×1 prism, x-min clamp, isotropic E=1
and ν=0.3, and vertical traction −1 on the centered 0.2×0.2 x-max patch.
The load integrates to −0.04 at every resolution. The physical filter
radius is 0.35, SIMP p=3, volume target 0.4, move limit 0.2 and change
tolerance 0.01 with a 100-update cap.

| Grid | Updates | Initial compliance | Final compliance | Stop |
|---|---:|---:|---:|---|
| 12×6×6 | 57 | 0.9501920 | 0.2385597 | change tolerance |
| 24×12×12 | 90 | 0.9847214 | 0.2448900 | change tolerance |

The independent Q1 assembly integrates clipped face tractions and matches
initial and final compliance within 2.39e−9 relative. Its maximum free
residual is 9.89e−11; force and moment imbalances are below 9.37e−13 and
5.32e−13. The fine response is 2.65% higher, so mesh independence is open.

The 24-grid threshold-0.5 solid preserves the clamp and load patches.
Attachments add 76 cells, giving 1,424 retained cells and volume 0.824074
(volume fraction 0.412037). Solid-only compliance is 0.1208324, maximum
displacement 3.07206, free residual 1.24e−11 and vertical force imbalance
5.52e−12. The realized solid uses full material and differs from the density
model. Response tolerance is 2e−6; solid residual and balance limits are 1e−8.

The [archive](../docs/assets/data/prismatic-cantilever-20261216/) contains
the fields, histories, independent references, resource traces and solid.
Run the two cases with `tools/topd2.py run`; use
`benchmarks/elasticity_3d_q1_reference.py` for each initial and final field.
The fine case also contains the realization settings for
`tools/topd2.py realize`.
