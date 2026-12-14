# Conformal P1 and cut Q1 ellipse heat comparison

A fixed-density comparison now checks the sampled cut-domain Q1 heat solve against a body-fitted P1 triangle solve on an off-center ellipse. Both use source 4, density 0.65, SIMP exponent 3, and minimum conductivity ratio 0.02. The cut ellipse comes from a 33×29 sampled level set; the conformal meshes use radial/angular levels 4×32, 8×64, and 16×128. The same 128 interior physical points are used for state comparisons. Conformal heat input is integrated over the actual straight-sided mesh with the same simplex quadrature used for area and compliance, rather than using the exact analytic ellipse area.

| Mesh | Area | Perimeter | Compliance | Relative heat balance | Algebraic residual | State RMS vs cut | State max vs cut |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cut Q1, 33×29 background | 0.968981 | — | 1.78235 | 4.93e−15 | 3.57e−14 | — | — |
| Conformal P1, 4×32 | 0.966399 | 3.66461 | 1.78657 | 0.118766 | 7.49e−16 | 0.009547 | 0.020487 |
| Conformal P1, 8×64 | 0.971075 | 3.66903 | 1.82185 | 0.0610745 | 1.88e−15 | 0.0111735 | 0.0179008 |
| Conformal P1, 16×128 | 0.972247 | 3.67013 | 1.83087 | 0.0309093 | 4.35e−15 | 0.0124207 | 0.0212953 |

The finest conformal mesh is within 1% of the cut area and within 5% of its compliance, and both area and perimeter approach the analytic ellipse values under refinement. Conformal heat balance also improves by about a factor of two per refinement. The common-point state RMS difference from the cut solution grows modestly across this ladder, so these data do not establish state convergence to the cut solution or pointwise parity. The cut and conformal geometries and discretizations differ; this is a validation comparison, not a mesh-convergence proof for the cut method. Conformal heat balance remains 3.09% on the 16×128 mesh and 0.779% on the refined 64×512 mesh.

Both discretizations solve the same fixed-density problem. This does not run nested density optimization and does not close Stage 7.B.2. Case loading, cut elasticity, and broader convergence/conditioning studies remain open.

## Refined cut-Q1 state comparison

The earlier state discrepancy was inconclusive because it held the cut background at 33×29 while refining only the conformal mesh. A separate fixed-density convergence executable now refines both discretizations and evaluates the same 128 interior points. The conformal sequence is 16×128, 32×256, and 64×512; successive common-point state RMS changes fall from `4.37e−4` to `1.30e−4`. Its finest solve uses 32,769 DoFs, with heat-balance error `7.79192e−3` and algebraic residual `2.11e−14`.

The cut-Q1 backgrounds 33×29, 65×57, and 129×113 have 223, 748, and 2,770 DoFs. Against the 64×512 conformal state, common-point RMS differences fall from `1.280e−2` to `2.322e−3` and `5.080e−4`; the maximum difference falls from `2.199e−2` to `8.249e−4`. At 129×113, cut area is `0.972408` versus conformal area `0.972613`, and compliance is `1.83159` versus `1.83371`. Cut solve residuals are below `2.43e−14`, and heat balance is below `1.91e−13`. This supports convergence between these discretizations on the sampled ellipse; it is not a proof of continuum error or a general cut-versus-conformal guarantee.

This separates heat-balance error from the analytic-area versus polygonal-mesh area gap. The measured boundary-flux imbalance remains 3.09% at 16×128 and falls to 0.779% at 64×512; it reflects the independent P1 boundary-flux recovery as well as discretization error. The run completed in 0.68 s with 120.8 MiB peak RSS under a 4 GiB process limit. Raw results are archived in [`docs/assets/data/conformal-ellipse-heat-refinement/`](../docs/assets/data/conformal-ellipse-heat-refinement/). Build and run the focused experiment with:

```sh
cmake -S . -B build/repo-serial
python3 tools/cmake_build.py build/repo-serial --target conformal_ellipse_heat_convergence --parallel 1
build/repo-serial/conformal_ellipse_heat_convergence
```

Reproduce with the serialized repository build and focused CTest: `python3 tools/cmake_build.py build/repo-serial --target test_conformal_ellipse_heat2d --parallel 1`, then `ctest --test-dir build/repo-serial -R '^conformal_ellipse_heat2d$' --output-on-failure`.
