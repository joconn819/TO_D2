# Half-MBB thresholded solid reanalysis, 60×20

## Purpose and scope

This is the first solid-only reanalysis of an optimized half-MBB topology in TO_D2. It uses the existing CPU Serial Q1/SIMP p=3/OC case and thresholds the final density at 0.5. The result is an internal implementation check, not a new literature reproduction; the density run's Q1 result is the existing Top88-matched comparison.

The solver constructs a conformal mesh from retained cells only, assigns full Young's modulus to every retained cell, and uses plane stress. It enforces the same MBB conditions as the optimizer: horizontal displacement fixed on the left boundary, a downward point force at the lower-left corner, and a vertical roller at the upper-right corner. The realized mask is required to be edge-connected and to retain both corner nodes.

## Results

The density optimizer stopped at update 126 with compliance 218.8005083073 and volume fraction 0.5. Thresholding at 0.5 retains 609 of 1,200 cells. The threshold mask contains four isolated island cells and one checkerboard point contact. Removing the islands and filling the single gap needed for a manifold STL leaves one connected component of 606 cells (realized fraction 0.505). Both endpoint cells were already present.

The same 606-cell solid was reanalyzed with Q1 and Q2 elements, changing only the solid-analysis order. Q1 uses 1,614 DOFs and returns compliance 198.8871542773, relative free residual 1.02e-12, and force imbalance 5.53e-12. Q2 uses 5,664 DOFs and returns compliance 210.2847785425, relative free residual 4.20e-12, and force imbalance 1.28e-11. Both runs use SparseDirectUMFPACK and fit under 70 MiB peak RSS. The 5.73% response difference is finite-mesh discretization evidence for this particular realized mask, not a Q2 literature reference or a mesh-convergence result. The thresholded binary part has a lower compliance than the penalized density model because its retained cells use full material stiffness; these responses belong to different material models and should not be read as a direct optimizer ranking.

The case runner now selects Q1 or Q2 for MBB solid reanalysis while keeping the optimization discretization independent. The Q2 case uses the same Q1 optimization and its mask was compared cell-for-cell with the Q1 solid run. The runner writes a watertight extruded STL, MBB-specific profile and realization record, and independent solid-reanalysis JSON. The whole-cell image and all run artifacts are archived in [`docs/assets/data/mbb-threshold-solid-60x20/`](../docs/assets/data/mbb-threshold-solid-60x20/).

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

The test also checks that a full mask exactly matches the existing half-MBB Q1 solve, that removing a connected interior cell increases compliance while preserving equilibrium, and that a mask omitting the loaded corner is rejected. The Python realization checks endpoint preservation, island removal, point-contact repair, closed STL volume, and record fields. The full JSON case-runner invocations reproduce the Q1-design/Q1-solid and Q1-design/Q2-solid paths under the 8 GiB process cap. The second case deliberately keeps `discretization.polynomial_degree=1` and selects `realization.solid_polynomial_degree=2`, isolating solid-analysis order.

To reproduce the Q2 solid analysis, build `topd2` as above and run:

```bash
ulimit -v 8388608
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 tools/topd2.py run cases/mbb-realized-q1-design-q2-solid-60x20.json \
  --executable build/repo-serial/topd2 \
  --output-dir build/mbb-q1-design-q2-solid
```

## Remaining work

The Q1/Q2 implementations now run through the JSON case runner and produce the same manifold STL and versioned MBB realization record before their full-material plane-stress reanalyses. Solid comparisons across refined meshes and an independent Q2 literature reference remain open; task 2.D.3 stays in progress.
