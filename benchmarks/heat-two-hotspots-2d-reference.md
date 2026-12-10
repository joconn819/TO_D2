# Simultaneous localized heat-source reference

## Classification and setup

`cases/heat-two-hotspots-2d-reference.json` is an internal numerical reference fixture, not a reproduction of a published topology-optimization problem. It exercises one uniform background source plus two simultaneous additive hot spots on a 24×16 Q1 square with a finite isothermal sink centered on x-min. The two boxes are mesh-aligned and occupy 1/16 of the domain each: the upper adds 2.0 heat units per area, and the lower adds 4.0. The full-density design fixes the PDE response independently of the optimizer; its single optimization update is only an integration check.

The reference implementation in `benchmarks/heat-two-hotspot-reference.py` independently assembles and solves the full-density Q1 problem with NumPy and 2×2 Gauss quadrature. It does not call deal.II or the TO_D2 solver. It records the source integral by region, compliance, maximum nodal temperature, free residual, and sink reactions.

## Results

The integrated source is 1.00000000 from the background, 0.12500000 from the upper hot spot, and 0.25000000 from the lower hot spot, for a total of 1.37500000. The independent reference reports thermal compliance 1.3158157403879813, maximum temperature 1.1901581122913054, and sink reaction 1.3750000000000955. The TO_D2 solid-only Q1 solve reports compliance 1.3158157403879205, maximum temperature 1.1901581122912479, and sink reaction 1.3750000000000329. The response differences are below 6e-14; both solves balance the source to better than 1e-13 relative error. All 384 cells remain solid, giving 425 Q1 nodal DoFs.

CPU Serial and CUDA Kokkos-design histories match exactly for this one-update full-density fixture. The CUDA run executes portable design kernels on the RTX 4060 Laptop GPU; deal.II finite-element assembly, state solve, and solid reanalysis remain host-side. The CUDA output also matches the independent reference.

## One mesh refinement pair

A second full-density case uses 48×32 cells and 1,617 Q1 nodal DoFs with the same physical geometry and mesh-aligned source/sink regions. Its independent reference and deal.II solid solve again match compliance and maximum temperature within 2e-13, and balance the 1.375 source input against sink reaction within 1.1e-13. Relative to 24×16, compliance increases 1.8845% and maximum temperature increases 1.5113%. This single refinement pair shows the response is still mesh-sensitive; it is not a convergence study.

CPU Serial and CUDA Kokkos-design histories match exactly at the refined resolution as well. Both the coarse and refined cases pass reference generation, optimization, realization, response, and heat-balance checks in CPU and CUDA-enabled CTest trees.

## Flux limitation

The reference additionally integrates the raw Q1 temperature gradient over the sink boundary. At 24×16 that diagnostic is 0.94989118, 30.9% below the 1.375 discrete reaction; at 48×32 the gap narrows to 22.3%. The raw cellwise gradient is not an equilibrated flux for this coarse Q1 solve, so it does not provide a conservative boundary heat-rate estimate. The global balance and per-sink totals use constrained-DoF reactions, whose sum is the discrete weak-form sink reaction. Flux recovery/equilibration and a refined-mesh study remain open before reporting local boundary fluxes as qualified results.

## Verification and next work

The coarse and refined independent-reference generators, CPU Serial case/output checks, CUDA case/output checks, and CPU/CUDA parity tests all pass under an 8 GiB address-space cap. The fixture verifies source-region order and integrated input, all-solid realization, independent response agreement, residuals, and global heat balance. The setup remains an internal reference; next freeze a published source/sink definition, optimize a nontrivial material layout, refine the mesh, and qualify recovered sink fluxes.
