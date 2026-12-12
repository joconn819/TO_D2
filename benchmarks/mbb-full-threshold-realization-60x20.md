# Full-domain MBB adaptation: 60×20 threshold realization

## Scope

This is an internal 3×1 plane-stress full-domain adaptation, not a reproduction of a published MBB benchmark. The optimized input is the archived, converged 60×20 SIMP density field. The two-field density-weighted filter remains enabled. Threshold 0.5 is used to create the solid mask, and the 2D profile is extruded to 0.05 m for STL export.

## Realization and solid response

The realization retains 602 cells (volume fraction 0.5016667), including the bottom-left pin, bottom-right vertical roller, and both cells adjacent to the centered top load. The mask has one edge-connected component. The resulting 3,156-triangle STL is consistently oriented, watertight, and has positive volume. No attachment or checkerboard repairs were required.

A separate solid-only Q1 plane-stress solve uses 1,570 displacement DoFs and 602 active cells. It reports compliance 21.8566406375, relative free residual 1.15e−13, and vertical force imbalance 4.97e−13.

The independent sparse Q1 reference for the *unthresholded density field* gives compliance 24.8566039618, within 4.85e−9 relative of the optimization application. That density response check is distinct from the solid-only response above.

## CPU and CUDA regression

The refined 60×20 CTest now runs the optimization, realization, and solid reanalysis on CPU Serial and CUDA. Output checks verify the realization tags, watertightness, connectedness, retained anchors, and equilibrium residuals. The CPU/CUDA history and final density parity check passes. All five targeted tests passed on this machine.

## Artifacts

- Interactive gallery: [full-MBB density, STL, and response](../docs/results.html#full-mbb-independent-reference)
- STL: [`mbb-full-center-load-refined-60x20-solid.stl`](../docs/assets/data/mbb-full-center-load-refined-60x20/serial-60x20-change001-20261212/mbb-full-center-load-refined-60x20-solid.stl)
- Realization record: [`mbb-full-center-load-refined-60x20-solid.realization.json`](../docs/assets/data/mbb-full-center-load-refined-60x20/serial-60x20-change001-20261212/mbb-full-center-load-refined-60x20-solid.realization.json)
- Solid reanalysis: [`mbb-full-center-load-refined-60x20-solid.reanalysis.json`](../docs/assets/data/mbb-full-center-load-refined-60x20/serial-60x20-change001-20261212/mbb-full-center-load-refined-60x20-solid.reanalysis.json)
- Independent Q1 density reference: [`mbb-full-center-load-refined-60x20-solid-reference.json`](../docs/assets/data/mbb-full-center-load-refined-60x20/serial-60x20-change001-20261212/mbb-full-center-load-refined-60x20-solid-reference.json)
- Base adaptation and broader limits: [`mbb-full-adaptation.md`](mbb-full-adaptation.md)
