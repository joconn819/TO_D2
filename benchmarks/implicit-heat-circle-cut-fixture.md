# Manufactured heat solve on an implicit disk

## Scope

This is a fixed-domain validation fixture for the first cut-heat Stage 7 slice. It does not add a case-file contract, density optimization, or general boundary handling.

The physical domain is a disk of radius 0.71 centered at (0.03, −0.02), represented by an analytic signed-distance field sampled on a uniform square background mesh over [−1.2, 1.2]². The physical region is Ω = { (x,y) : (x−x_c)²+(y−y_c)² < R² }. The manufactured problem is

\[
-\Delta u = 4 \quad\text{in }\Omega,\qquad
u=R^2-(x-x_c)^2-(y-y_c)^2,\qquad
u=0\quad\text{on }\partial\Omega.
\]

Q1 elements are assigned to inside and cut cells; outside cells use `FE_Nothing`. deal.II `NonMatching::FEValues` supplies cut-volume and immersed-surface quadrature. The symmetric Nitsche penalty is 10, and the face ghost-penalty coefficient is 0.5. CG with SSOR solves the assembled system. The reported boundary heat rate includes the Nitsche penalty contribution, consistent with the discrete weak form.

## Results

| Background grid | Active DoFs | L2 error | Relative algebraic residual | Relative Nitsche heat-balance error |
| ---: | ---: | ---: | ---: | ---: |
| 16×16 | 109 | 1.40126e−2 | <1e−9 | 1.41265e−15 |
| 32×32 | 363 | 3.04959e−3 | <1e−9 | 1.68564e−14 |

The circle area error decreases under refinement. Both cases report one closed embedded-interface component, zero nonmanifold interface vertices, and no intersected cell with an empty inside quadrature rule.

A separate 16×16 placement sweep checks cut-cell robustness at the same mesh spacing:

| Circle center | Radius | Minimum nonempty cut fraction | CG iterations | Relative heat-balance error |
| --- | ---: | ---: | ---: | ---: |
| (0.00, 0.00) | 0.71 | 0.071852 | 15 | <1e−8 |
| (0.037, 0.037) | 0.72 | 0.00527066 | 17 | <1e−8 |
| (0.03, −0.02) | 0.71 | 0.000530461 | 15 | 1.41265e−15 |

The minimum cut fraction is computed from the nonmatching inside quadrature divided by the background-cell area. The sweep demonstrates that this fixture completes for very small represented cut cells; three placements do not establish uniform conditioning or a general stabilization bound.

## Reproduction

```bash
ulimit -v 4194304
cmake --build build/repo-serial --target test_implicit_heat2d --parallel 1
ctest --test-dir build/repo-serial --output-on-failure -R '^implicit_heat2d$'
```

The focused geometry checks can be run with:

```bash
ctest --test-dir build/repo-serial --output-on-failure \
  -R '^(implicit_heat2d|cut_cell2d|sampled_level_set2d|implicit_circle2d)$'
```

## Remaining work

The fixture only handles one circular Dirichlet boundary. General sampled fields, explicit physical tag-to-boundary-condition mapping, clipped outer-box boundaries, broader mesh and cut-fraction studies, heat optimization, and cut elasticity remain open. The local cut-cell geometry descriptor remains a preflight/diagnostic layer; the PDE quadrature currently comes from deal.II's nonmatching FE machinery.
