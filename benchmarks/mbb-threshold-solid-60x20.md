# Half-MBB thresholded solid reanalysis, 60×20

## Purpose and scope

This is the first solid-only reanalysis of an optimized half-MBB topology in TO_D2. It uses the existing CPU Serial Q1/SIMP p=3/OC case and thresholds the final density at 0.5. The result is an internal implementation check, not a new literature reproduction; the density run's Q1 result is the existing Top88-matched comparison.

The solver constructs a conformal mesh from retained cells only, assigns full Young's modulus to every retained cell, and uses plane stress. It enforces the same MBB conditions as the optimizer: horizontal displacement fixed on the left boundary, a downward point force at the lower-left corner, and a vertical roller at the upper-right corner. The realized mask is required to be edge-connected and to retain both corner nodes.

## Results

The density optimizer stopped at update 126 with compliance 218.8005083073 and volume fraction 0.5. Thresholding at 0.5 retains 609 of 1,200 cells. The threshold mask contains four isolated island cells and one checkerboard point contact. Removing the islands and filling the single gap needed for a manifold STL leaves one connected component of 606 cells (realized fraction 0.505). Both endpoint cells were already present.

The same 606-cell solid was reanalyzed at Q1 and Q2 on the original 60×20 mesh and after one uniform refinement. Refinement splits each retained design cell into 2×2 full-material cells, preserving the exterior boundary and corner conditions. Q1 compliance changes from 198.8871542773 (1,614 DOFs) to 206.9764835183 (5,664 DOFs); Q2 changes from 210.2847785425 (5,664 DOFs) to 214.3024435401 (21,036 DOFs). All four runs use SparseDirectUMFPACK and stay below 70 MiB peak RSS. The single-refinement response changes are 4.07% for Q1 and 1.91% for Q2, so more refinements are needed before claiming convergence. Q2 has no independent literature reference. The thresholded binary part has a lower compliance than the penalized density model because its retained cells use full material stiffness; these responses belong to different material models and should not be read as a direct optimizer ranking.

The case runner now selects Q1 or Q2 solid analysis and one bounded uniform refinement level independently of the optimization discretization. All four runs reuse the same Q1 design mask; refined masks preserve it by cell subdivision. The runner writes a watertight extruded STL, MBB-specific profile and realization record, and independent solid-reanalysis JSON. The whole-cell image and all run artifacts are archived in [`docs/assets/data/mbb-threshold-solid-60x20/`](../docs/assets/data/mbb-threshold-solid-60x20/).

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

The test also checks that a full mask exactly matches the existing half-MBB Q1 solve, that removing a connected interior cell increases compliance while preserving equilibrium, and that a mask omitting the loaded corner is rejected. The Python realization checks endpoint preservation, island removal, point-contact repair, closed STL volume, and record fields. The four JSON case-runner inputs reproduce Q1/Q2 solid analysis at levels 0 and 1 under the 8 GiB process cap. Every case keeps `discretization.polynomial_degree=1`, so the Q1-optimized density field is held fixed while `realization.solid_polynomial_degree` and the solid-only `realization.solid_refinement_level` select analysis order and mesh resolution.

To reproduce the Q2 level-0 solid analysis, build `topd2` as above and run:

```bash
ulimit -v 8388608
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 tools/topd2.py run cases/mbb-realized-q1-design-q2-solid-60x20.json \
  --executable build/repo-serial/topd2 \
  --output-dir build/mbb-q1-design-q2-solid
```

## Remaining work

The Q1/Q2 implementations now run through the JSON case runner and produce the same manifold STL and versioned MBB realization record before their full-material plane-stress reanalyses. A deeper response ladder and an independent Q2 literature reference remain open, so task 2.D.3 stays in progress.
