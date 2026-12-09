# Translated and anisotropic 2D geometry integration checks

These two small cases verify that generated 2D domains can carry a nonzero origin and unequal extents through case validation, normalized load/source/sink regions, finite-element optimization, density VTU output, threshold realization, and solid-only reanalysis.

- Elasticity cantilever: 12×8 cells, origin `[1.25, -0.75]`, physical extents 3.0×1.5; three OC updates.
- Heat volume-to-sink: 12×8 cells, origin `[-1.5, 0.75]`, physical extents 2.4×0.8; three OC updates with a normalized source region and centered sink patch.

Both cases ran with CPU Serial and CUDA design kernels. CPU/CUDA final densities, realization profiles, and STL files are byte-identical. Maximum objective-history differences are in `manifest.json`. Independent solid reanalysis reports relative free residuals below 1.5×10⁻⁹; elasticity vertical force imbalance is 1.2×10⁻¹⁰, and heat balance error is 2.3×10⁻¹¹.

The heat run also verifies volume fraction against physical domain area; it finishes at 0.4 on the 1.92 m² rectangle. The earlier implementation treated the requested fraction as an absolute area target. These tests exercise input and geometry plumbing only. Their 0.001 realization threshold retains all 96 cells, and the three-update outputs are not topology-quality results or academic benchmarks.

The case schema currently allows variable translated extents for 2D cantilevers and 2D heat `volume_to_sink`. Half-MBB, `uniform_square_center_sink`, all 3D generated domains, and imported meshes retain their existing canonical restrictions.
