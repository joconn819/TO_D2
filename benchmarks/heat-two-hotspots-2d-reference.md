# Simultaneous localized heat-source reference

## Classification and setup

`cases/heat-two-hotspots-2d-reference.json` is an internal numerical reference fixture, not a reproduction of a published topology-optimization problem. It exercises one uniform background source plus two simultaneous additive hot spots with a finite isothermal sink centered on x-min. The two boxes are mesh-aligned and occupy 1/16 of the domain each: the upper adds 2.0 heat units per area, and the lower adds 4.0. The full-density design fixes the PDE response independently of the optimizer; its single optimization update is only an integration check.

The reference implementation in `benchmarks/heat-two-hotspot-reference.py` independently assembles and solves the full-density Q1 problem with NumPy and 2×2 Gauss quadrature. It does not call deal.II or the TO_D2 solver. It records source integrals by region, compliance, maximum nodal temperature, free residual, and sink reactions.

## Three-level mesh ladder

All three cases preserve the same physical geometry and normalized, mesh-aligned source and sink regions. Integrated input is 1.0 from the background, 0.125 from the upper hot spot, and 0.25 from the lower hot spot, totaling 1.375.

| Mesh | Q1 nodal DoFs | Independent compliance | Maximum temperature | Relative compliance change from previous mesh | Raw gradient gap from discrete reaction |
|---|---:|---:|---:|---:|---:|
| 24×16 | 425 | 1.3158157403879813 | 1.1901581122913054 | — | 30.9% |
| 48×32 | 1,617 | 1.3406124766662866 | 1.2081444340119385 | +1.8845% | 22.3% |
| 96×64 | 6,305 | 1.3530125241801420 | 1.2171204774617055 | +0.9250% | 15.9% |

For each mesh, the independent NumPy response and TO_D2 solid-only deal.II response agree within 6e-14, 2e-13, and 2e-13 respectively. Source/reaction balance remains within 1.1e-12 relative error, and all cells remain solid. The 96×64 run's free residual is 2.54e-14 in deal.II reanalysis; the independent reference residual is 1.11e-13. Compliance increments are shrinking, but the 96×64 value still differs by 0.925% from the preceding level. Three levels do not establish asymptotic convergence.

CPU Serial and CUDA Kokkos-design histories match exactly at all three resolutions. CUDA accelerates portable design kernels on the RTX 4060 Laptop GPU; finite-element assembly, state solve, and solid reanalysis remain host-side. Both backends pass their reference and response checks under an 8 GiB address-space cap.

## Flux limitation

The reference integrates the raw Q1 temperature gradient over the sink boundary as a diagnostic. That value is below the discrete constrained-DoF reaction by 30.9%, 22.3%, and 15.9% on the three respective meshes. This raw cellwise gradient is not an equilibrated flux and must not be treated as a conservative local boundary heat-rate estimate. Global balance and per-sink totals use constrained-DoF reactions, whose sum is the discrete weak-form sink reaction. Flux recovery/equilibration remains open before reporting local boundary fluxes as qualified results.

## Verification and next work

The independent-reference generators, CPU Serial case/output checks, CUDA case/output checks, and CPU/CUDA parity tests pass at all three resolutions. The fixture verifies source-region order and integrated input, all-solid realization, independent response agreement, residuals, and global heat balance. This is internal numerical verification, not a literature reproduction or optimized topology. Next freeze a published source/sink definition, optimize a nontrivial material layout, extend the mesh ladder, and qualify recovered sink fluxes.
