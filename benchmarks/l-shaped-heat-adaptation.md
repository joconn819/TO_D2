# L-shaped heat conductor: boundary-flux adaptation

## Status and source

This is an internal input and solver-integration case inspired by Appendix C
of Onodera and Yamada, “A topology optimization method for managing transient
thermal and vibration effects with eigenvalues and steady-state constraints,”
*International Journal of Heat and Mass Transfer* 246 (2025), 127083
([article and DOI](https://doi.org/10.1016/j.ijheatmasstransfer.2025.127083)).
Appendix C specifies a 1 m × 1 m envelope with a 0.5 m × 0.5 m upper-right
void, a fixed-temperature top-left boundary, and an inward heat flux of
100 W/m² on the lower-right boundary. It also constrains temperature in a
central region.

This is **not a reproduction**. The implementation now applies the stated
100 W/m² flux to the lower half of the right edge (0.5 m long), holds the
top-left 0.5 m edge at zero temperature, and insulates the other exposed
edges. The heat-source density is zero. With the 2D model's unit-depth
convention, the prescribed boundary load integrates to 50 W per metre of
depth. Positive flux means heat entering the domain. The central maximum-
temperature constraint, level-set method, and full material and numerical
specification are not implemented; details needed to reproduce the paper are
also incomplete. Keep this case labeled an adaptation.

## Resolved case

`cases/heat-l-shaped-32x32.json` imports the generated MSH 2.2 grid from
`cases/heat-l-shaped-32x32.msh`; regenerate it with
`python3 tools/generate_l_shaped_heat_mesh.py cases/heat-l-shaped-32x32.msh`.
The mesh has a 32 × 32 bounding grid, 768 active Q1 quadrilaterals, 256
explicit nondesign void cells, and area 0.75 m². Removed upper-right cells are
absent from the finite-element mesh and remain void in the structured role
map.

The optimization uses NAND, OC, SIMP p=3, a two-field density filter with
0.05 m radius, a 30% volume target, assembled Q1 heat solves, and 40 updates.
The state problem has 833 DoFs. The CUDA backend accelerates the Kokkos design
operations; the assembled finite-element state solve remains CPU-based.

## Results

| Backend | Initial thermal compliance | Final thermal compliance | Volume | Final gray fraction | Updates | Stop |
|---|---:|---:|---:|---:|---:|---|
| Serial | 237571.19772305246 | 18450.407626368193 | 0.300000000000000 | 0.123046875 | 40 | Iteration limit |
| CUDA design backend | 237571.19772305246 | 18450.407626367956 | 0.300000000000001 | 0.123046875 | 40 | Iteration limit |

Across 41 history rows, the maximum Serial/CUDA objective difference is
5.18e−9 (4.20e−14 relative); final cell-density fields are identical. The
fixed budget is an integration baseline rather than a convergence claim.

A fixed-density boundary-flux check verifies zero volumetric heat generation
and a 50 W/m integrated prescribed load. Its postprocessed global boundary
flux balance error improves from 1.79e−3 on the imported 32 × 32 mesh to
1.06e−3 after uniform refinement to 64 × 64 (3201 state DoFs); the refined
error is 2.13e−5 of the applied load. This checks convergence of the raw Q1
boundary-gradient integral, not equilibrated local flux recovery.

## Archived artifacts

The case, mesh, histories, density fields, solver traces, domain-role maps,
resolved configurations, and Serial/CUDA parity summary are archived under
[`benchmarks/data/heat-l-shaped-32x32/`](data/heat-l-shaped-32x32/). The
density preview is
[`docs/assets/data/heat-l-shaped-32x32/density.svg`](../docs/assets/data/heat-l-shaped-32x32/density.svg).

## Next work

1. Add a central-region maximum-temperature response and derivative, with a
   documented smooth maximum such as KS. Verify its gradient, residual, and
   behavior against the paper's stated 10 K limit and 20 K to 10 K comparison.
2. Recover the exact central evaluation region, material properties, and
   numerical settings; define a response tolerance and run a comparison
   before calling this a reproduction.
3. Refine the conformal optimization grid and track compliance, temperature,
   and flux balance. Add the case to the academic benchmark acceptance matrix
   once the constrained response is supported.
