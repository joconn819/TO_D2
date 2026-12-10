# Half-MBB thresholded solid reanalysis, 60×20

## Purpose and scope

This is the first solid-only reanalysis of an optimized half-MBB topology in TO_D2. It uses the existing CPU Serial Q1/SIMP p=3/OC case and thresholds the final density at 0.5. The result is an internal implementation check, not a new literature reproduction; the density run's Q1 result is the existing Top88-matched comparison.

The solver constructs a conformal mesh from retained cells only, assigns full Young's modulus to every retained cell, and uses plane stress. It enforces the same MBB conditions as the optimizer: horizontal displacement fixed on the left boundary, a downward point force at the lower-left corner, and a vertical roller at the upper-right corner. The realized mask is required to be edge-connected and to retain both corner nodes.

## Results

The density optimizer stopped at update 126 with compliance 218.8005083073 and volume fraction 0.5. Thresholding at 0.5 retains 609 of 1,200 cells. The threshold mask contains four isolated island cells and one checkerboard point contact. Removing the islands and filling the single gap needed for a manifold STL leaves one connected component of 606 cells (realized fraction 0.505). Both endpoint cells were already present.

The independent full-material plane-stress solve uses 1,614 analysis DOFs and returns compliance 198.8871542773, maximum displacement 198.8871542773, relative free-DOF residual 1.02e-12, and relative vertical force imbalance 5.53e-12. The thresholded binary part has a lower compliance than the penalized density model because its retained cells use full material stiffness; these responses belong to different material models and should not be read as a direct optimizer ranking.

The case runner now writes a watertight extruded STL, MBB-specific profile and realization record, and independent solid-reanalysis JSON. The whole-cell image and all run artifacts are archived in [`docs/assets/data/mbb-threshold-solid-60x20/`](../docs/assets/data/mbb-threshold-solid-60x20/).

## Reproduction

Build and run the focused test with one build job and a process memory cap:

```bash
ulimit -v 8388608
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  cmake --build build/tests-serial -j1 --target elasticity_mbb
ulimit -v 8388608
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  build/tests-serial/elasticity_mbb serial
```

The test also checks that a full mask exactly matches the existing half-MBB Q1 solve, that removing a connected interior cell increases compliance while preserving equilibrium, and that a mask omitting the loaded corner is rejected. The Python realization checks endpoint preservation, island removal, point-contact repair, closed STL volume, and record fields. The full JSON case-runner invocation reproduces the optimizer, STL, and solid reanalysis under the 8 GiB process cap.

## Remaining work

The Q1 implementation now runs through the JSON case runner and produces a manifold STL, versioned MBB realization record, and full-material plane-stress reanalysis. Q2 solid reanalysis, solid comparisons across the Q1/Q2 refinement ladders, and an independent Q2 literature reference remain open; task 2.D.3 stays in progress.
