# Fixed-domain cut elasticity manufactured patch

A standalone Q1 plane-strain elasticity solve now exercises an immersed elliptical boundary on a 33×29 Cartesian background grid. The manufactured displacement is affine with nonzero constant strain and stress. The solver uses vector-valued FE_Q/FE_Nothing active cells, symmetric Nitsche enforcement of exact displacement on the embedded boundary, and a direct sparse solve.

| Measure | Result | Gate |
|---|---:|---:|
| Active displacement DoFs | 502 | nonzero |
| L2 displacement error | 1.82846e−8 | ≤3e−8 |
| Relative algebraic residual | 2.79e−16 | ≤1e−10 |
| Relative embedded traction error | 1.662e−3 | ≤2e−3 |
| Normalized net force imbalance | 1.518e−5 | ≤2e−5 |

The exact affine field is representable in Q1; the remaining displacement and traction differences measure cut quadrature and solve behavior. This is a fixed-domain manufactured operator check. It adds no ghost stabilization, density interpolation, or optimizer coupling and therefore does not establish conditioning for small cuts or close Stage 7's fixed-domain optimization gate. Clipped exterior boundaries and general physical boundary maps also remain open.

Reproduce with `python3 tools/cmake_build.py build/repo-serial --target test_implicit_elasticity2d --parallel 1` and `ctest --test-dir build/repo-serial -R '^implicit_elasticity2d$' --output-on-failure`.
