# Conformal P1 and cut Q1 ellipse heat comparison

A fixed-density comparison now checks the sampled cut-domain Q1 heat solve against a body-fitted P1 triangle solve on an off-center ellipse. Both use source 4, density 0.65, SIMP exponent 3, and minimum conductivity ratio 0.02. The cut ellipse comes from a 33×29 sampled level set; the conformal meshes use radial/angular levels 4×32, 8×64, and 16×128. The same 128 interior physical points are used for state comparisons.

| Mesh | Area | Perimeter | Compliance | Relative heat balance | Algebraic residual | State RMS vs cut | State max vs cut |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cut Q1, 33×29 background | 0.968981 | — | 1.78235 | 4.93e−15 | 3.57e−14 | — | — |
| Conformal P1, 4×32 | 0.966399 | 3.66461 | 1.78657 | 0.124418 | 7.49e−16 | 0.009547 | 0.020487 |
| Conformal P1, 8×64 | 0.971075 | 3.66903 | 1.82185 | 0.0625821 | 1.88e−15 | 0.0111735 | 0.0179008 |
| Conformal P1, 16×128 | 0.972247 | 3.67013 | 1.83087 | 0.0312985 | 4.35e−15 | 0.0124207 | 0.0212953 |

The finest conformal mesh is within 1% of the cut area and within 5% of its compliance, and both area and perimeter approach the analytic ellipse values under refinement. Conformal heat balance also improves by about a factor of two per refinement. The common-point state RMS difference from the cut solution grows modestly across this ladder, so these data do not establish state convergence to the cut solution or pointwise parity. The cut and conformal geometries and discretizations differ; this is a validation comparison, not a mesh-convergence proof for the cut method. Conformal heat balance remains 3.13% on the finest mesh.

Both discretizations solve the same fixed-density problem. This does not run nested density optimization and does not close Stage 7.B.2. Case loading, cut elasticity, and broader convergence/conditioning studies remain open.

Reproduce with the serialized repository build and focused CTest: `python3 tools/cmake_build.py build/repo-serial --target test_conformal_ellipse_heat2d --parallel 1`, then `ctest --test-dir build/repo-serial -R '^conformal_ellipse_heat2d$' --output-on-failure`.
