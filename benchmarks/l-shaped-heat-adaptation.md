# L-shaped heat conductor: initial adaptation

## Status and source

This is an internal input and solver integration case inspired by Appendix C
of Onodera and Yamada, “A topology optimization method for managing transient
thermal and vibration effects with eigenvalues and steady-state constraints,”
*International Journal of Heat and Mass Transfer* 246 (2025), 127083
([article and DOI](https://doi.org/10.1016/j.ijheatmasstransfer.2025.127083)).
Appendix C uses a 1 m × 1 m envelope with a 0.5 m × 0.5 m upper-right void,
a fixed-temperature top-left boundary, and a heat-flux load on the lower-right
boundary. Its study also constrains temperature in a central region.

This run is **not a reproduction**. It uses the cited L geometry, but uses a
uniform internal heat source, a zero-temperature top-left sink, and insulated
remaining edges. It does not implement the paper's prescribed boundary heat
flux, central maximum-temperature constraint, level-set method, or full
material and solver specification. The case exists to exercise a genuinely
nonrectangular conformal input on the current density optimizer.

## Resolved case

`cases/heat-l-shaped-32x32.json` imports the generated MSH 2.2 grid from
`cases/heat-l-shaped-32x32.msh`; regenerate it with
`python3 tools/generate_l_shaped_heat_mesh.py cases/heat-l-shaped-32x32.msh`.
The mesh has a 32 × 32 bounding grid, 768 active Q1 quadrilaterals, and area
0.75 m². Removed upper-right cells are carried as nondesign voids in the
structured role map and are absent from the finite-element mesh.

The optimization uses NAND, OC, SIMP p=3, a two-field density filter with
0.05 m radius, a 30% volume target, assembled Q1 heat solves, and 40 updates.
The fixed-temperature sink covers the top-left 0.5 m edge. The heat-source
parameter is 1.0 in the repository's solver units; this run does not assert a
physical unit calibration.

## Results

| Backend | Initial thermal compliance | Final thermal compliance | Volume | Updates | Stop |
|---|---:|---:|---:|---:|---|
| Serial | 18.674500840796359 | 2.4414554841171929 | 0.3000000000000001 | 40 | Iteration limit |
| CUDA design backend | 18.674500840796359 | 2.4414554841171929 | 0.3000000000000001 | 40 | Iteration limit |

Both runs report 833 Q1 state DoFs. Across 41 history rows, the maximum
CPU/CUDA objective difference is 3.82e−14; the final cell-density fields are
identical. The CUDA backend covers Kokkos design operations; the assembled
finite-element state solve remains CPU-based. The final gray fraction is
0.344727, so this fixed-budget result is an integration baseline, not a
converged or binary design.

## Archived artifacts

The case, mesh, history, density, solver traces, and resolved configuration are
archived under [`benchmarks/data/heat-l-shaped-32x32/`](data/heat-l-shaped-32x32/).
The final density preview is [`docs/assets/data/heat-l-shaped-32x32/density.svg`](../docs/assets/data/heat-l-shaped-32x32/density.svg).

## Next work

1. Add boundary-flux inputs and integrate the paper's lower-right 100 W/m²
   load with explicit units.
2. Add the central-region maximum-temperature constraint and verify its
   derivative, constraint residual, and response against the reported 10 K
   limit and 20 K to 10 K comparison.
3. Recover the paper's complete material and numerical settings, define a
   comparison tolerance, and run a documented reproduction or retain the
   adaptation label if details cannot be recovered.
4. Refine the conformal grid and compare objective, temperature, and heat
   balance; then add the case to the academic benchmark acceptance matrix.
