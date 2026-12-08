# Heat response inequality: first implementation

This result archive exercises MMA with two inequalities in heat optimization: the existing volume bound and a named-region mean-temperature upper bound. The heat objective remains thermal compliance. The response constraint uses the mean-temperature adjoint; the residual is normalized as `(mean_temperature - upper_bound) / scale <= 0`.

The 2D 8×4 and 3D 4×3×2 cases are short CPU Serial/CUDA integration checks. They verify case parsing, the optimizer update, final residual reporting, and backend parity. Their densities are gray and the budgets are too small for topology conclusions.

A separate 3D 16×16×16 CPU run used 60 MMA updates. The optimizer loop took 9.64 seconds and the full runner process peaked at 317,760 KiB RSS under an 8 GiB virtual-memory cap. Thermal compliance fell from 11.904616 to 2.418067, volume fraction ended at 0.299897, and the normalized mean-temperature residual moved from 0.02 to -0.771848. It stopped at the iteration limit; the final gray fraction was 0.572266. This is a larger fixed-budget integration/visualization run, not a converged or academic benchmark result.

The 3D image is an isometric cutaway that draws complete voxels and keeps density-dependent transparency. It uses a display threshold of 0.5 to make higher-density regions easier to see; the saved VTU retains the continuous density field.

## Reproduction

Run each checked case with the normal runner and select Serial or CUDA:

```sh
python3 tools/topd2.py run cases/heat-mean-temperature-constraint-2d.json \
  --executable build/repo-cuda-shared/topd2 --backend serial --output-dir build/constraint-2d
python3 tools/topd2.py run cases/heat-mean-temperature-constraint-2d.json \
  --executable build/repo-cuda-shared/topd2 --backend cuda --output-dir build/constraint-2d-cuda
python3 tools/topd2.py run cases/heat-mean-temperature-constraint-3d.json \
  --executable build/repo-cuda-shared/topd2 --backend serial --output-dir build/constraint-3d
python3 tools/topd2.py run cases/heat-mean-temperature-constraint-3d-refined.json \
  --executable build/repo-cuda-shared/topd2 --backend serial --output-dir build/constraint-3d-refined
```

A CUDA run overrides the case backend only for design kernels; finite-element assembly and state/adjoint solves remain CPU-side. CTest repeats both small cases on Serial and CUDA and checks their summaries, constraint feasibility, and cross-backend parity.
