# 512×256 matrix-free heat with geometric multigrid

This archive contains two repetitions from committed source `56de37474e634afe1068eff5a9cc9395715a12be` and the checked-in case in `case.json`.

- `optimization-only/` is the one-thread CPU performance run. It omits density export and realization.
- `final-field/` is the normal-output run used to produce the gallery density image.
- `density-preview.png` is rendered from the VTU using `benchmarks/render_heat_geometric_mg_density.py`.

Both run manifests record `working_tree_dirty=true` because the unrelated, untracked top-level `results/` directory was present. No tracked source or case files were modified during either run. The output-specific normal run is not used for the preconditioner runtime or memory comparison.
