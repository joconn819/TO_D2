# Manufactured heat solve on an implicit disk

## Scope

This is a fixed-domain validation fixture for Stage 7.A. The solver accepts caller-supplied row-major sampled fields on explicit bounds, selects the embedded-interface Dirichlet condition by its geometry tag, and assigns distinct IDs to all four exterior box sides. Selected box sides receive cut-face Nitsche Dirichlet data; unselected physical portions have the natural zero-flux condition. Case loading and density optimization are not implemented.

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

A 32×28-cell background grid on `[-1.2,1.3] × [-1.1,1.1]` supplies samples of an off-center ellipse with semiaxes 0.72 and 0.43. Its negative region stays strictly inside the background box. The manufactured field is `u=1.2−x²−y²`, so the selected embedded interface has nonzero, spatially varying Dirichlet data. The solve uses 223 DoFs, relative algebraic residual below 1e−9, L2 error 1.79083e−3, and relative Nitsche heat-balance error 2.51724e−13. Unknown embedded or exterior boundary tags are rejected.

This check validates arbitrary sampled input for one closed embedded interface and explicit selection of its metadata tag. The tag is not a deal.II exterior-face boundary ID.

## Sampled-ellipse cut-fraction and mesh screen

Twelve sampled ellipse solves combine four square background grids with three subcell placements (centers `(0,0)`, `(0.025,0.025)`, and `(0.037,0.037)`). The ellipse semiaxes remain 0.72 and 0.43, the box is `[-1.2,1.2]²`, and each solve uses the same Q1, Nitsche, ghost-penalty, CG, and SSOR settings as the manufactured check. Every case has nonempty cut-cell quadrature, relative algebraic residual below 1.1e−12, and relative heat-balance error below 1.4e−12.

| Background grid | Active DoFs across placements | Smallest cut fraction | Largest CG iterations | Maximum residual | Maximum heat-balance error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16×16 | 73–81 | 5.08849e−4 | 16 | 1.08e−12 | 9.81e−13 |
| 24×24 | 145–155 | 5.79958e−6 | 17 | 3.95e−13 | 4.81e−13 |
| 32×32 | 233–248 | 1.11275e−5 | 19 | 1.09e−12 | 8.53e−13 |
| 48×48 | 480–489 | 2.72807e−5 | 25 | 1.01e−12 | 1.40e−12 |

The most severe represented cut is not monotone with mesh spacing because each grid samples a different interface placement. The CG count rises with mesh size while all twelve small systems converge cleanly; this is a targeted robustness screen, not a uniform conditioning bound or a large-mesh preconditioner qualification.

## Extended fixed-density screen at 64×64 through 192×192

To extend the mesh ladder through the sampled-case entry point, its nodal-grid limit now supports up to 40,000 values and sampled heat CSV inputs are capped at 1 MiB. Twelve Serial fixed-density ellipse cases use the same geometry, density, source, Nitsche penalty, and ghost penalty as the earlier screen. Their responses report CG count, smallest nonempty intersected-cell volume fraction, and empty intersected-cell count.

| Background grid | Center | DoFs | Intersected cells | Minimum cut fraction | CG iterations | Relative residual | Heat-balance error | Compliance |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64×64 | (0, 0) | 821 | 124 | 1.42405e−2 | 34 | 1.62e−14 | 3.94e−14 | 1.8242024 |
| 64×64 | (0.025, 0.025) | 816 | 122 | 5.08362e−5 | 35 | 1.25e−14 | 3.28e−14 | 1.8241736 |
| 64×64 | (0.037, 0.037) | 822 | 124 | 1.75222e−4 | 34 | 1.66e−14 | 4.03e−14 | 1.8242569 |
| 96×96 | (0, 0) | 1,747 | 184 | 1.20270e−4 | 47 | 5.50e−15 | 4.51e−14 | 1.8299863 |
| 96×96 | (0.025, 0.025) | 1,747 | 184 | 1.20270e−4 | 47 | 5.58e−15 | 4.37e−14 | 1.8299863 |
| 96×96 | (0.037, 0.037) | 1,746 | 184 | 9.99899e−5 | 46 | 1.35e−14 | 7.07e−14 | 1.8299772 |
| 128×128 | (0, 0) | 3,005 | 244 | 7.45494e−4 | 58 | 6.49e−15 | 1.07e−13 | 1.8317929 |
| 128×128 | (0.025, 0.025) | 3,020 | 246 | 1.09450e−5 | 58 | 1.09e−14 | 1.12e−13 | 1.8318161 |
| 128×128 | (0.037, 0.037) | 3,006 | 244 | 3.64623e−5 | 58 | 8.19e−15 | 1.08e−13 | 1.8317937 |
| 192×192 | (0, 0) | 6,599 | 368 | 1.27540e−4 | 83 | 5.24e−15 | 2.60e−13 | 1.8330289 |
| 192×192 | (0.025, 0.025) | 6,599 | 368 | 1.27540e−4 | 83 | 5.25e−15 | 2.59e−13 | 1.8330289 |
| 192×192 | (0.037, 0.037) | 6,603 | 368 | 5.48124e−6 | 84 | 4.39e−15 | 2.63e−13 | 1.8330301 |

All twelve cases have zero empty intersected cells. The most severe cut fraction changes with placement and is not monotone across the mesh ladder; the 192×192 minimum is 5.48e−6. With SSOR(ω=1.2), the maximum CG count rises from 35 at 64×64 to 47 at 96×96, 58 at 128×128, and 84 at 192×192. Residuals remain below 1.1e−14 and heat-balance errors below 2.7e−13. Placement compliance spans less than 0.005% within each mesh; the 128×128 to 192×192 response shift is about 0.067%. These fixed-density runs show the current SSOR path remains reliable, but do not establish a uniform conditioning bound, asymptotic convergence, or improvement over another preconditioner. The archive is [`docs/assets/data/implicit-heat-cut-conditioning-64-192/`](../docs/assets/data/implicit-heat-cut-conditioning-64-192/).

## Fixed-domain SIMP derivative and cut-volume check

The same sampled ellipse is analyzed with one density per retained background cell (190 design cells), SIMP exponent 3, minimum density 0.05, and minimum conductivity ratio 0.02. Homogeneous Dirichlet data are applied on the embedded tag; ghost-penalty stabilization is independent of density in this first derivative slice. The thermal-compliance response is 1.78235. The analytic derivative includes the cut-volume stiffness and density-scaled Nitsche matrix terms. Centered re-solves with step `1e−5` check one fully inside cell and one boundary-adjacent cut cell:

| Design cell | Compliance derivative difference | Cut-volume derivative difference |
| --- | ---: | ---: |
| Interior | 1.33431e−11 | 5.31131e−13 |
| Cut | 4.94887e−11 | 2.14747e−12 |

The normalized cut-volume gradient sums to one within 6.66e−15, and the uniform 0.65 design has volume fraction 0.65. This is a fixed-density derivative check only: no density filter, optimizer, conformal comparison, or optimization case contract is included.

## Filtered design-gradient chain check

The retained-cell point filter uses physical cell centers, the cut-volume
measures above, and radius 0.16. It maps design variables to physical SIMP
density; compliance and normalized cut-volume derivatives are propagated back
with the filter transpose. Centered full re-solves perturb one interior and
one cut-cell design variable:

| Design variable | Compliance derivative difference | Cut-volume derivative difference |
| --- | ---: | ---: |
| Interior | 2.06256e−11 | 1.77569e−12 |
| Cut | 1.06369e−10 | 1.59215e−12 |

The transposed cut-volume gradient sums to one within 6.00e−15. The checks use
the same row-normalized, measure-weighted point-filter implementation as the
other irregular-mesh design paths. This verifies the fixed-domain derivative
chain; it does not yet connect a filter to a cut-domain optimizer or establish
agreement with a conformal boundary patch.

## Full-space cut heat SAND pilot

The cut assembler now exposes its sparse state Jacobian, load vector, and
per-cell stiffness derivative blocks. A full-space SQP uses those blocks with
the filtered design variables and cut-volume inequality on the same 190-cell,
223-DoF ellipse. With filter radius 0.16, SIMP exponent 3, conductivity ratio
0.02, target volume 0.40, and two SQP updates, thermal compliance falls from
6.13570 to 6.09564. Final volume is 0.40000 and the reassembled PDE residual
is 7.77e−16. The run stops at its two-update cap, so it verifies assembly,
constraint, filter-chain, and state-restoration integration rather than
convergence. This is an initial full-space SAND path; the planned nested
density-optimization comparison and matched conformal patch are still open.

## Clipped exterior-face tag check

A sampled radius-0.91 circle centered at `(-0.437,0)` is clipped by the `x_min` side of a 32×32 background grid on `[-1.2,1.2]²`. The embedded arc uses tag 1; the physical `x_min` face uses exterior tag 10 and receives the manufactured polynomial’s inhomogeneous Nitsche data. Nonmatching face quadrature integrates only the part of the box face inside the sampled domain. The selected face measure is 0.989891, L2 error is 2.23415e−3, algebraic residual is below 1e−9, and total embedded-plus-exterior heat-balance error is 1.62289e−12. Running with tag 10 unselected gives zero exterior Dirichlet measure and L2 error 0.388426, confirming that tag selection changes the solution. Unknown exterior tags are rejected.

All four sides have distinct exterior IDs and may be independently selected for the manufactured Dirichlet condition. The separate fixed-density case path supports scalar and nodal prescribed temperatures on selected exterior tags. This manufactured fixture does not exercise arbitrary condition types or density optimization.

## Clipped exterior-face tag check

A sampled radius-0.91 circle centered at `(-0.437,0)` is clipped by the `x_min` side of a 32×32 background grid on `[-1.2,1.2]²`. The embedded arc uses tag 1; the physical `x_min` face uses exterior tag 10 and receives the same manufactured polynomial’s inhomogeneous Nitsche data. Nonmatching face quadrature integrates only the part of the box face inside the sampled domain. The selected face measure is 0.989891, L2 error is 2.23415e−3, algebraic residual is below 1e−9, and total embedded-plus-exterior heat-balance error is 1.62289e−12. Running with tag 10 unselected gives zero exterior Dirichlet measure and L2 error 0.388426, confirming that the selected face condition changes the solution. Unknown exterior tags are rejected.

All four sides have distinct exterior IDs; each may independently be selected for the manufactured Dirichlet condition. The separate fixed-density case path supports a scalar or nodal temperature map on each selected exterior tag. This manufactured fixture does not exercise arbitrary condition types or density optimization.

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

The validation solver handles one embedded tag and selected exterior box-face tags. Fixed-density case loading supports scalar and nodal temperatures on selected exterior tags. Multiple immersed conditions, arbitrary boundary-condition types, mesh/placement screens beyond 192×192, sampled-domain heat optimization, and cut elasticity remain open. The local cut-cell geometry descriptor remains a preflight/diagnostic layer; PDE quadrature comes from deal.II's nonmatching FE machinery.
