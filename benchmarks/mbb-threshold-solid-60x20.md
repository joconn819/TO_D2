# Half-MBB thresholded solid reanalysis, 60×20

## Purpose and scope

This is the first solid-only reanalysis of an optimized half-MBB topology in TO_D2. It uses the existing CPU Serial Q1/SIMP p=3/OC case and thresholds the final density at 0.5. The result is an internal implementation check, not a new literature reproduction; the density run's Q1 result is the existing Top88-matched comparison.

The solver constructs a conformal mesh from retained cells only, assigns full Young's modulus to every retained cell, and uses plane stress. It enforces the same MBB conditions as the optimizer: horizontal displacement fixed on the left boundary, a downward point force at the lower-left corner, and a vertical roller at the upper-right corner. The realized mask is required to be edge-connected and to retain both corner nodes.

## Results

The density optimizer stopped at update 126 with compliance 218.8005083073 and volume fraction 0.5. Thresholding at 0.5 retains 609 of 1,200 cells. The threshold mask contains four isolated island cells; removing them leaves one connected component of 605 cells (realized fraction 0.50417). This case required no endpoint attachment cells because both force/support corner cells were already present.

The independent full-material plane-stress solve uses 1,612 analysis DOFs and returns compliance 198.9571279048, maximum displacement 198.9571279048, relative free-DOF residual 9.91e-13, and relative vertical force imbalance 7.32e-12. The thresholded binary part has a lower compliance than the penalized density model because its retained cells use full material stiffness; these responses belong to different material models and should not be read as a direct optimizer ranking.

The archived mask and metrics are in [`docs/assets/data/mbb-threshold-solid-60x20/`](../docs/assets/data/mbb-threshold-solid-60x20/). The mask image shows the whole-cell 2D realized topology. The underlying optimized density and its run record remain in [`docs/assets/data/mbb-optimized-q1-q2-60x20/q1/`](../docs/assets/data/mbb-optimized-q1-q2-60x20/q1/).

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

The test also checks that a full mask exactly matches the existing half-MBB Q1 solve, that removing a connected interior cell increases compliance while preserving equilibrium, and that a mask omitting the loaded corner is rejected. The optimized-mask check independently reruns the 60×20 density optimization before thresholding and reanalysis.

## Remaining work

The solid-mask solver is now available as a C++ API and covered by the half-MBB mechanics check. It is not yet connected to the JSON case runner or Python realization record path, does not export an STL, and has not yet reanalyzed the optimized Q2 field. Add those artifacts and compare Q1/Q2 solid responses on matched meshes before closing roadmap task 2.D.3.
