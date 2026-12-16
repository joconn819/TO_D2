# Half-MBB thresholded solid reanalysis, 60×20

## Purpose and scope

This is the first solid-only reanalysis of an optimized half-MBB topology in TO_D2. It uses the existing CPU Serial Q1/SIMP p=3/OC case and thresholds the final density at 0.5. The result is an internal implementation check, not a new literature reproduction; the density run's Q1 result is the existing Top88-matched comparison.

The solver constructs a conformal mesh from retained cells only, assigns full Young's modulus to every retained cell, and uses plane stress. It enforces the same MBB conditions as the optimizer: horizontal displacement fixed on the left boundary, a downward point force at the lower-left corner, and a vertical roller at the upper-right corner. The realized mask is required to be edge-connected and to retain both corner nodes.

## Results

The density optimizer stopped at update 126 with compliance 218.8005083073 and volume fraction 0.5. Thresholding at 0.5 retains 609 of 1,200 cells. The threshold mask contains four isolated island cells and one checkerboard point contact. Removing the islands and filling the single gap needed for a manifold STL leaves one connected component of 606 cells (realized fraction 0.505). Both endpoint cells were already present.

The same 606-cell solid was reanalyzed at Q1 and Q2 on the original 60×20 mesh and after uniform refinements. Q1 now covers 60×20, 120×40, 240×80, 480×160, and 960×320; Q2 covers 60×20, 120×40, and 240×80. Refinement splits each retained design cell into 2×2 full-material cells per level, preserving the exterior boundary and corner conditions. Q1 compliance is 198.8871542773 (1,614 DoFs), 206.9764835183 (5,664 DoFs), 211.9803205511 (21,036 DoFs), 215.5211168669 (80,868 DoFs), and 218.4121255995 (316,884 DoFs). Q2 compliance is 210.2847785425 (5,664 DoFs), 214.3024435401 (21,036 DoFs), and 217.3167071098 (80,868 DoFs). Successive response changes shrink from 4.07% to 2.42% to 1.67% to 1.34% for Q1 and from 1.91% to 1.41% for Q2; the additional Q1 rung is useful discretization evidence but the ladder is not a convergence certificate. The 480×160 Q1 direct reanalysis takes 0.89 s and peaks at 301,620 KiB under the 8 GiB process cap. The 960×320 Q1 solve takes 3.76 s and peaks at 1,104,244 KiB under a stricter 4 GiB process cap. The normal runner caps Q2 at level 2; a [bounded level 3 probe](mbb-q2-level3-probe.md) now measures 1.28 GiB peak RSS for the canonical mask. Q2 has no independent literature reference. The thresholded binary part has a lower compliance than the penalized density model because its retained cells use full material stiffness; these responses belong to different material models and should not be read as a direct optimizer ranking.

The case runner now selects Q1 or Q2 solid analysis and up to four uniform refinement levels for Q1 (two for Q2), independently of the optimization discretization. All runs reuse the same Q1 design mask; refined masks preserve it by cell subdivision. The Q1 480×160 and 960×320 case inputs, solid responses, and resource traces are archived. Both analyses reference the original 606-cell profile and byte-identical STL by relative path and hash. The runner writes a watertight extruded STL, MBB-specific profile and realization record, and independent solid-reanalysis JSON. The whole-cell image and all run artifacts are archived in [`docs/assets/data/mbb-threshold-solid-60x20/`](../docs/assets/data/mbb-threshold-solid-60x20/).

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

The test also checks that a full mask exactly matches the existing half-MBB Q1 solve, that removing a connected interior cell increases compliance while preserving equilibrium, and that a mask omitting the loaded corner is rejected. The Python realization checks endpoint preservation, island removal, point-contact repair, closed STL volume, and record fields. The original six JSON case-runner inputs reproduce Q1/Q2 solid analyses at levels 0, 1, and 2; two additional cases reproduce Q1 levels 3 and 4. The level-4 Q1 run uses a 4 GiB process cap; the others use 8 GiB. Every case keeps `discretization.polynomial_degree=1`, so the Q1-optimized density field is held fixed while `realization.solid_polynomial_degree` and the solid-only `realization.solid_refinement_level` select analysis order and mesh resolution.

To reproduce the Q2 level-0 solid analysis, build `topd2` as above and run:

```bash
ulimit -v 8388608
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 tools/topd2.py run cases/mbb-realized-q1-design-q2-solid-60x20.json \
  --executable build/repo-serial/topd2 \
  --output-dir build/mbb-q1-design-q2-solid
```


The additional Q1 960×320 solid reanalysis can be reproduced directly from the archived realized profile under a 4 GiB process cap:

```bash
ulimit -v 4194304
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /usr/bin/time -v -o OUTPUT.gnu-time.txt build/repo-serial/topd2 \
  --solid-mbb-profile docs/assets/data/mbb-threshold-solid-60x20/q1-design-q1-level2-solid/profile.json \
  --solid-output OUTPUT.reanalysis.json --young-modulus 1 --poisson-ratio 0.3 \
  --point-force -1 --solid-fe-degree 1 --solid-refinement-level 4 \
  --linear-solver SparseDirectUMFPACK --solver-tolerance 1e-10 \
  --solver-max-iterations 1000
```

## Remaining work

The Q1/Q2 implementations run through the JSON case runner and produce the same manifold STL and versioned MBB realization record before full-material plane-stress reanalysis. Q1 now reaches level 4 at 960×320: 316,884 DoFs, compliance 218.4121, 1.34% response change from level 3, and 1,104,244 KiB peak RSS under a 4 GiB cap. The 480×160 rung uses 80,868 DoFs and 301,620 KiB peak RSS. The response ladder is not a convergence certificate. Q2 above level 2 remains deliberately preflight-rejected until assembled-matrix memory is measured at that size. The filtered mask/STL is byte-identical to the earlier refinement levels. Further refinement, broader Q2 mesh evidence, an independent Q2 literature reference, and convergence estimates remain open; task 2.D.3 stays in progress.
