# Sampled implicit heat reference case

The fixed-density sampled ellipse now runs through the standard case-file entry point. `cases/implicit-ellipse-heat-reference.json` names the sampled level-set CSV, nodal dimensions and physical bounds, plus the uniform density, a positive constant volumetric heat source, and SIMP/Nitsche controls. The CSV stores signed level-set values in row-major order with `mesh.nx` columns and `mesh.ny` rows. Validation resolves the supplied nodal grid without changing its sampling.

Run from the repository root after building the application:

```sh
python3 tools/cmake_build.py build/repo-serial --target topd2 --parallel 1
python3 tools/topd2.py validate cases/implicit-ellipse-heat-reference.json
python3 tools/topd2.py run cases/implicit-ellipse-heat-reference.json \
  --executable build/repo-serial/topd2 --output-dir build/implicit-ellipse-reference
```

The case uses a 33×29 nodal grid (32×28 background cells), ellipse semi-axes 0.72 and 0.43, source 4, density 0.65, SIMP exponent 3, and minimum conductivity ratio 0.02. The compiled run reports 190 active cells, 60 intersected cells, 223 DoFs, area 0.9689810306298503, thermal compliance 1.782350837600794, generated heat 3.875924122519401, relative heat-balance error 4.93e−15, and algebraic residual 3.56e−14. It writes a resolved JSON case, a staged copy of the level-set CSV, and a result JSON under the output directory.

This entry point supports only 2D heat, fixed uniform density, a positive constant source, and the sampled-level-set representation on the Serial backend. It is a reference analysis, not an optimization case. Sampled-domain design optimization, spatially varying source maps, sampled-domain design optimization, elasticity case loading, and arbitrary implicit geometries in the shared optimizer pipeline remain open.

## Nodal source map

An optional `implicit_heat_reference.source_samples_file` supplies a nonnegative source value at every node of the same `mesh.nx` by `mesh.ny` grid and bounds as the signed level-set samples. Values are stored row-major, validated, staged by the case runner, and bilinearly interpolated at cut-cell quadrature points. When the file is absent, the positive scalar `source` remains in effect.

A constant-2 nodal field reproduces the scalar-source-2 case (compliance 3.3776510). A varying field with nodal source 0.25 on the left half and 4.0 on the right half gives generated heat 2.8636261, compliance 1.2224915, relative heat balance 1.09e−15, and algebraic residual 4.21e−14 on the clipped circle with tag-10 homogeneous data. This verifies source interpolation and file staging for fixed-density analysis; design optimization and broader spatial boundary maps remain open.

## Case-selectable exterior tags

The fixed-density case schema accepts a unique list of canonical exterior box tags (10=`x_min`, 11=`x_max`, 12=`y_min`, 13=`y_max`) in `implicit_heat_reference.dirichlet_box_boundary_tags`. Selected clipped portions receive Dirichlet Nitsche treatment; unselected portions use natural zero flux. Optional `implicit_heat_reference.dirichlet_box_boundary_values` maps selected tag strings to finite prescribed temperatures. A selected tag without an explicit value retains homogeneous zero data. Two checked-in cases use the same 33×33 sampled circle (center −0.437, radius 0.91) on bounds [-1.2,1.2]²:

| Case | Selected exterior measure | Compliance | Relative heat balance | Algebraic residual |
|---|---:|---:|---:|---:|
| `implicit-clipped-circle-heat-natural-reference` | 0 | 18.0360781 | 5.17e−14 | 8.47e−14 |
| `implicit-clipped-circle-heat-xmin-dirichlet-reference` | 0.9898915 | 13.5106041 | 1.24e−15 | 4.95e−14 |
| temporary tag-10 case, source 2.0 | 0.9898915 | 3.3776510 | 1.24e−15 | 2.48e−14 |

The distinct compliance confirms that selecting tag 10 changes the boundary-value problem. The CLI regression also creates a temporary case with tag 10 set to temperature 1.0: compliance rises from 13.5106041 to 15.3945293 while selected boundary measure stays 0.9898915, heat-balance error is 1.51e−13, and algebraic residual is 7.42e−13. Halving the source to 2.0 with the same homogeneous tag-10 boundary reduces compliance by a factor of four, as expected for a linear PDE with the load-scaled compliance. A centered density finite difference on an exterior cut cell agrees with the returned compliance derivative within 2e−4 while using both the varying source map and nonzero tag-10 temperature; for nonzero boundary data the solver computes the compliance adjoint rather than assuming the state is its own adjoint. Run the cases with `tools/topd2.py run` and the compiled executable as in the ellipse example above, using separate output directories. Per-tag spatial boundary maps now accept case-relative CSVs with one finite temperature per level-set node. For tag 10, the y-varying field T=0.5+0.5y gives compliance 14.4525667 on the unchanged 0.9898915 selected measure, with heat-balance error 6.66e−14 and algebraic residual 1.75e−13. The test also checks the varying source and nonzero boundary-data density derivative by centered finite difference. General spatial maps on other geometry types, multiple embedded-interface tags, sampled heat optimization, and elasticity case loading remain open.
