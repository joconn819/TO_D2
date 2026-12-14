# Manufactured heat solve on an implicit disk

## Scope

This is a fixed-domain validation fixture for Stage 7.A. The solver now accepts caller-supplied row-major sampled fields on explicit bounds, selects the embedded-interface Dirichlet condition by its geometry tag, and applies inhomogeneous Nitsche data for a manufactured solution. The selected interface is currently the one embedded tag (1); clipped exterior box boundaries, case loading, and density optimization are not implemented.

The physical domain is a disk of radius 0.71 centered at (0.03, −0.02), represented by an analytic signed-distance field sampled on a uniform square background mesh over [−1.2, 1.2]². The physical region is Ω = { (x,y) : (x−x_c)²+(y−y_c)² < R² }. The manufactured problem is

\[
-\Delta u = 4 \quad\text{in }\Omega,\qquad
u=R^2-(x-x_c)^2-(y-y_c)^2,\qquad
u=0\quad\text{on }\partial\Omega.
\]

Q1 elements are assigned to inside and cut cells; outside cells use `FE_Nothing`. deal.II `NonMatching::FEValues` supplies cut-volume and immersed-surface quadrature. The symmetric Nitsche penalty is 10, and the face ghost-penalty coefficient is 0.5. CG with SSOR solves the assembled system. Nodal samples are transferred through the matching Q1 field and checked cell by cell against the geometry preview. The reported boundary heat rate includes the Nitsche penalty residual `(u-g)`, consistent with the discrete weak form.

## Results

| Background grid | Active DoFs | L2 error | Relative algebraic residual | Relative Nitsche heat-balance error |
| ---: | ---: | ---: | ---: | ---: |
| 16×16 | 109 | 9.68588e−3 | <1e−9 | 1.58217e−14 |
| 32×32 | 363 | 1.94379e−3 | <1e−9 | 1.39065e−14 |

The circle area error decreases under refinement. Both cases report one closed embedded-interface component, zero nonmanifold interface vertices, and no intersected cell with an empty inside quadrature rule.

A separate 16×16 placement sweep checks cut-cell robustness at the same mesh spacing:

| Circle center | Radius | Minimum nonempty cut fraction | CG iterations | Relative heat-balance error |
| --- | ---: | ---: | ---: | ---: |
| (0.00, 0.00) | 0.71 | 0.071852 | 15 | <1e−8 |
| (0.037, 0.037) | 0.72 | 0.00527066 | 17 | <1e−8 |
| (0.03, −0.02) | 0.71 | 0.000530461 | 15 | 1.41265e−15 |

The minimum cut fraction is computed from the nonmatching inside quadrature divided by the background-cell area. The sweep demonstrates that this fixture completes for very small represented cut cells; three placements do not establish uniform conditioning or a general stabilization bound.

## General sampled-field and tag-selection check

A 32×28-cell background grid on `[-1.2,1.3] × [-1.1,1.1]` supplies samples of an off-center ellipse with semiaxes 0.72 and 0.43. Its negative region stays strictly inside the background box. The manufactured field is `u=1.2−x²−y²`, so the selected embedded interface has nonzero, spatially varying Dirichlet data. The solve uses 223 DoFs, relative algebraic residual below 1e−9, L2 error 1.79083e−3, and relative Nitsche heat-balance error 2.51724e−13. The test also rejects an unknown boundary tag and any sampled negative region touching the background box.

This check validates arbitrary sampled input for one closed embedded interface and explicit selection of its metadata tag. The tag is not a deal.II exterior-face boundary ID; multiple physical tags and clipped outer-box boundary conditions remain future work.

## Reproduction

```bash
ulimit -v 4194304
python3 tools/cmake_build.py build/repo-serial --target test_implicit_heat2d --parallel 1
ctest --test-dir build/repo-serial --output-on-failure -R '^implicit_heat2d$'
```

The focused geometry checks can be run with:

```bash
ctest --test-dir build/repo-serial --output-on-failure \
  -R '^(implicit_heat2d|cut_cell2d|sampled_level_set2d|implicit_circle2d)$'
```

## Remaining work

The validation solver handles one embedded tag and requires the negative region to stay inside the sampled grid. It does not provide case-file contracts, multiple immersed conditions, clipped outer-box boundaries, broader mesh and cut-fraction studies, heat optimization, or cut elasticity. The local cut-cell geometry descriptor remains a preflight/diagnostic layer; PDE quadrature comes from deal.II's nonmatching FE machinery.
