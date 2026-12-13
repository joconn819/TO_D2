# Stage 6.A.2: elasticity SAND Jacobian actions

The elasticity SAND state and design Jacobian-vector actions now have centered finite-difference checks, and both Jacobian-transpose identities are checked by dot products. The test uses two generated Q1 plane-strain cases:

| Case | Mesh and domain | Load patch | State FD error | Design FD error | State transpose error | Design transpose error |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| 1 | 4×3, default 2×1 domain | Centered, width 0.31; patch clips across cell rows | 5.30e−12 | 1.54e−11 | 0 | 0 |
| 2 | 3×2, shifted 3.1×1.3 domain | Center 0.37, width 0.42 | 1.28e−12 | 3.78e−12 | 3.33e−16 | 0 |

The checks use nonuniform physical density, independent directions, and centered perturbations of the residual while holding the other argument fixed. Direction vectors include constrained DoFs, so the clamped-row identity block is covered. The clipped traction is part of the residual load and cancels from both derivative checks.

Run the focused check with:

```sh
cmake --build build/repo-serial --target test_elasticity_sand --parallel 1
ctest --test-dir build/repo-serial --output-on-failure \
  -R '^elasticity_sand_jacobian_actions$'
```

The check covers one state per case and two structured Q1 setups. It does not establish multi-state coupling, response-gradient accuracy, optimizer convergence beyond the archived 8×4 pilot, or scale qualification. The selected adapter remains capped at 32 design cells and 128 state DoFs.
