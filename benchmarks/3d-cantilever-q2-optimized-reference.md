# 3D cantilever optimized-field Q2 reference

**Status:** verified optimized-field response check. The independent Q2 and TO_D2 compliance values agree within 5.9e−13 relative, and both equilibrium checks pass. This is an internal discretization check, not a literature reproduction or convergence certificate.

## Frozen field and problem

The script takes the source 16×16×32 Q1 case and archived VTU as positional inputs, plus the target 8×8×16 Q2 case using `--target-q2-case`. It checks the source mesh/VTU identity, then conservatively coarsens the Q1 field by taking the arithmetic mean of each aligned 2×2×2 block. Each Q2 cell receives that block mean, preserving total material volume and global mean density (both means are 0.40000000004863523). The script checks the mesh identity and every value in the Q2 case's `initial_design_file` against the computed field before solving. Both the independent solve and TO_D2 fixed-density case use the same 1,024 values in structured z-y-x order.

The target Q2 mesh has 9,537 nodes and 28,611 displacement DoFs. The physical domain remains 2×1×1, E=1, ν=0.3, SIMP p=3, minimum stiffness ratio 0.001, fully clamped x-min face, and vertical traction −1 on the centered 0.20×0.20 patch on x-max. The clipped patch resultant is −0.04.

The source case is [`elasticity-cantilever-16x16x32-realization.json`](../cases/elasticity-cantilever-16x16x32-realization.json), and the optimized density is [`density.vtu`](../docs/assets/data/elasticity-cantilever-16x16x32-realization/density.vtu). The application comparison is configured by [`elasticity-cantilever-q2-optimized-field-8x8x16.json`](../cases/elasticity-cantilever-q2-optimized-field-8x8x16.json) and its mesh-identity-bound initial field [`elasticity-cantilever-q2-optimized-field-8x8x16-density.json`](../cases/elasticity-cantilever-q2-optimized-field-8x8x16-density.json).

[`tools/independent_q2_3d_cantilever.py`](../tools/independent_q2_3d_cantilever.py) independently assembles tensor-product 27-node Q2 hexahedra with 3×3×3 Gauss quadrature, then solves with SciPy CG and diagonal preconditioning. It reports the true free-DoF residual, force and moment balance, and can compare against the TO_D2 initial compliance. Raw COO assembly is capped at 1 GiB by default; run sequentially under the repository's 4 GiB process cap with one numerical thread.

## Results

The independent SciPy Q2 solve reports compliance 0.1617447400768655 after 392 diagonally preconditioned CG iterations. TO_D2 reports 0.16174474007677039 with direct SparseDirectUMFPACK; relative difference is 5.88077e−13. The independent true free-DoF residual is 8.99045e−11, force imbalance is 3.09824e−14, and moment imbalance is 2.63985e−13. TO_D2's recomputed true residual is 8.25326e−13. All values pass the thresholds below. The independent raw COO triplet estimate is 102.52 MiB, and both runs stayed within their 4 GiB process caps.

| Quantity | Independent Q2 | TO_D2 Q2 fixed field | Acceptance |
| --- | ---: | ---: | --- |
| Compliance | 0.1617447400768655 | 0.16174474007677039 | relative difference 5.88077e−13; ≤ 2e−6 |
| Relative free residual | 8.99045e−11 | 8.25326e−13 | each ≤ 1e−9 |
| Relative force imbalance | 3.09824e−14 | — | ≤ 1e−8 |
| Relative moment imbalance | 2.63985e−13 | — | ≤ 1e−8 |

The application case runs zero optimization iterations. The independent script verifies the target mesh identity and all 1,024 initial-design values exactly before solving. The VTU output checker allows 6e−8 absolute error for float32 export quantization and still rejects changed or reordered fields. CPU and CUDA application outputs pass; their response histories agree within the backend parity tolerance. CTest registers both backend runs, the optional SciPy reference, output checks, and parity.

## Reproduction

Install NumPy and SciPy from [`reference-requirements.txt`](reference-requirements.txt), configure `TO_D2_REFERENCE_PYTHON` to that interpreter, then build and run the Q2 CTest group sequentially under its 4 GiB caps:

```sh
cmake -S . -B build/app \
  -DTO_D2_REFERENCE_PYTHON=/path/to/python-with-numpy-and-scipy
python3 tools/cmake_build.py build/app --target topd2 --parallel 1
ctest --test-dir build/app --output-on-failure -j1 \
  -R '^elasticity_q2_optimized_field_'
```

The independent-reference test consumes the archived source VTU, checks the Q2 application's initial-compliance summary, and writes its comparison JSON under the build directory. To run it directly after a fixed-density application solve:

```sh
python3 tests/check_elasticity_q2_optimized_field.py \
  build/case-runs/elasticity-cantilever-q2-optimized-field-8x8x16-serial/elasticity-cantilever-q2-optimized-field-8x8x16 \
  cases/elasticity-cantilever-q2-optimized-field-8x8x16-density.json \
  build/references/elasticity-cantilever-q2-optimized-field-8x8x16.json 2e-6
```

The independent JSON records the source VTU hash, canonical coarse-density hash, target initial-design JSON hash, solver residual, and equilibrium metrics. Do not use the uniform-density Q2 rung as the optimized-field comparator.

## Scope limits

This comparison evaluates one frozen Q1-optimized field after conservative coarsening and Q2 state analysis. It does not compare optimization trajectories, verify design sensitivities, establish an h/p convergence rate, qualify a fixed physical filter under refinement, or reproduce a published 3D cantilever definition. The current target is a modest 8×8×16 Q2 mesh (28,611 DoFs), not the requested 16×16×32 Q1 scale anchor; a refined optimized-field Q2 comparison remains future work.
