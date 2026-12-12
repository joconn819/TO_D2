# Generated 2D elasticity domain regions

## Purpose

This is the first elasticity implementation of the generated domain-role contract. It checks that named rectangles can mark designable cells, fixed solid, and keep-out cells while the optimizer and density filter continue to operate on the designable portion of the cantilever.

## Case and result

[`cases/elasticity-domain-regions-2d.json`](../cases/elasticity-domain-regions-2d.json) uses an 8 × 4 Q1 NAND cantilever. The 32 cells contain 26 design cells, four fixed-solid cells, and two keep-out cells. A two-update OC run reduced compliance from 112.02702517620109 to 83.275299796777873 and reached a design-domain volume fraction of 0.4. The fixed solid stayed at density 1; keep-out cells stayed at the configured density floor, 0.001. The case runner archived the resolved rectangles and a y-major run-length-encoded role map.

Serial and CUDA case runs completed under 4 GiB runtime caps. Final compliance differed by 7.1 × 10⁻¹⁴, volume fraction by 1.1 × 10⁻¹⁶, and the final density cells matched. The Serial/CUDA C++ optimization checks also passed regional OC, MMA, and GCMMA smoke runs, including fixed-value and design-volume assertions.

## Current contract

- Generated 2D NAND cantilever compliance optimization only.
- OC, MMA, and GCMMA with two-field density filtering; one load case.
- Fixed-solid and keep-out rectangles may not cover clamp or load-attachment cells.
- Passive values enter the density-filter input. Only designable cells are optimizer variables and count toward the volume budget. The filter transpose is gathered back to those variables, and its fixed-cell volume contribution is handled as an affine target offset.
- Fixed solid is assigned density 1. Keep-out uses `minimum_density` as an ersatz material in the elasticity solve.

Projection, regularization, one-field sensitivity mapping, BESO, checkpoints, multiple load cases, 3D regions, imported-mesh regions, material IDs, and role-aware solid reanalysis remain unsupported. The density-weighted BESO filter remains selected and unchanged. The tiny two-update case is an integration check; it does not establish convergence or topology quality. Elasticity interface-gradient finite differences and a refined regional benchmark remain open.

## Verification

```text
ctest --test-dir build/repo-cuda-host --output-on-failure -R elasticity_domain_regions
  5/5 passed (Serial run/output, CUDA run/output, backend parity)

python3 tests/test_case_config.py
  133 passed

python3 tests/test_topd2_runner.py
  18 passed
```

The C++ elasticity optimization executable was run on Serial and CUDA with a 4 GiB runtime cap. Builds used one job and an 8 GiB virtual-memory cap.
