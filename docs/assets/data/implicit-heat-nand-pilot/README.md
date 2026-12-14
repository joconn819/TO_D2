# Fixed-domain cut-heat nested NAND pilot

This archive records the first nested density optimization on the sampled cut-heat ellipse. The run has 190 active cut cells and 223 state DoFs. It uses SIMP `p=3`, minimum density 0.05, conductivity ratio 0.02, filter radius 0.16, and a cut-area-weighted volume limit of 0.40. The nested MMA loop stops after 64 updates when the maximum design change stays below `1e-3` for five updates. Compliance falls from 6.13569567245 to 2.78476948211, final volume is 0.40, and the final PDE residual and heat-balance error are 5.53e−14 and 5.83e−14.

Centered full re-solves check the filter-transposed compliance and cut-volume derivatives at a fully inside cell and a boundary cut with represented fraction `0.005822`. Relative errors are at most `3.04e−7` for compliance and `2.23e−7` for volume.

The final cut-cell physical density was transferred to conformal triangle quadrature by nearest active background-cell center. Across conformal meshes 16×128, 32×256, 64×512, and 128×1024, the compliance rises from 3.25743 to 3.39953 while the cut solve reports 2.78477. At 128×1024 (131,073 DoFs), the relative compliance difference is 18.1%, common-point state RMS difference is 0.217, and heat-balance error is 0.624%. The two finest conformal states still differ by RMS 0.00900. The conformal result is approaching a stable response but does not match the coarse cut solve; this exposes an unresolved cut/conformal response and density-transfer gap, not a parity pass.

Files:

- [`case.json`](case.json) — geometry and optimization settings.
- [`level-set.csv`](level-set.csv) — row-major nodal signed distance samples.
- [`final-active-density.csv`](final-active-density.csv) — final design and filtered physical density by active background cell.
- [`optimization-history.csv`](optimization-history.csv) — all 64 nested state/optimizer records.
- [`stdout.txt`](stdout.txt) — gradient checks and all conformal refinement measurements.
- [`resource.txt`](resource.txt) — GNU time record under a 4 GiB process limit (54.41 s, 349,084 KiB peak RSS).
- [`results.json`](results.json) — machine-readable summary and limitations.

Reproduce with `cmake --build build/repo-serial --target implicit_heat_nested_nand --parallel 1`, then run `build/repo-serial/implicit_heat_nested_nand <output-directory>`. The executable is a development benchmark; the new nested optimizer is not yet connected to the case-file CLI.
