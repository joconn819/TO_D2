# Generated 2D heat domain regions

## Scope

This first role-map slice covers generated 2D NAND heat `volume_to_sink` optimization. A case can define named axis-aligned physical rectangles with the roles `design`, `nondesign_solid`, or `nondesign_void`. Bounds must align with generated cell faces within the geometry tolerance; overlapping selections are rejected. Unassigned cells default to `design`.

Fixed solid cells use density 1. Keep-out cells use the configured minimum density and remain in the heat PDE at that conductivity floor. The volume fraction is measured over design cells only. Density filtering sees the fixed values as inputs, while the sensitivity is pulled back through the transpose and gathered only on active cells. The runner writes a compact, y-major `.domain-regions.json` role map beside the resolved case.

## Verification

The 8×4 case in [`cases/heat-domain-regions-2d.json`](../cases/heat-domain-regions-2d.json) ran 20 OC updates with the two-field density filter and a 0.4 design-domain volume target.

| Measure | Result |
| --- | ---: |
| Design cells | 22 |
| Fixed-solid cells | 8 |
| Keep-out cells | 2 |
| Initial thermal compliance | 7.4541024973 |
| Final thermal compliance | 3.9110906089 |
| Final design-domain volume fraction | 0.4000000000 |
| Runtime memory cap | 4 GiB per run |

Serial and CUDA case runs both passed checks for fixed densities, active-cell volume, archived role map, and objective history. The CPU/CUDA history parity test passed. A separate four-update regional GCMMA case also matched CPU/CUDA histories and retained volume 0.4 (final objective 5.38263). The C++ heat optimization test passed on Serial and CUDA for OC and MMA, including a directional finite-difference check at filtered region interfaces, zero passive-cell sensitivities, and invariance to arbitrary input values in passive cells. These results verify wiring and derivatives, not convergence or topology quality.

## Remaining work

This slice still uses one base material. It does not assign independent material IDs, support 3D or elasticity, accept Gmsh physical cell groups for optimization, or carry role and material maps through h/hp transfer, realization, and heterogeneous solid reanalysis. Smooth projection and regularization are rejected for regional cases until their fixed-cell and derivative semantics are implemented.
