# Sampled implicit heat reference case

The fixed-density sampled ellipse now runs through the standard case-file entry point. `cases/implicit-ellipse-heat-reference.json` names the sampled level-set CSV, nodal dimensions and physical bounds, plus the uniform density and SIMP/Nitsche controls. The CSV stores signed level-set values in row-major order with `mesh.nx` columns and `mesh.ny` rows. Validation resolves the supplied nodal grid without changing its sampling.

Run from the repository root after building the application:

```sh
python3 tools/cmake_build.py build/repo-serial --target topd2 --parallel 1
python3 tools/topd2.py validate cases/implicit-ellipse-heat-reference.json
python3 tools/topd2.py run cases/implicit-ellipse-heat-reference.json \
  --executable build/repo-serial/topd2 --output-dir build/implicit-ellipse-reference
```

The case uses a 33×29 nodal grid (32×28 background cells), ellipse semi-axes 0.72 and 0.43, source 4, density 0.65, SIMP exponent 3, and minimum conductivity ratio 0.02. The compiled run reports 190 active cells, 60 intersected cells, 223 DoFs, area 0.9689810306298503, thermal compliance 1.782350837600794, generated heat 3.875924122519401, relative heat-balance error 4.93e−15, and algebraic residual 3.56e−14. It writes a resolved JSON case, a staged copy of the level-set CSV, and a result JSON under the output directory.

This entry point supports only 2D heat, fixed uniform density, source 4, and the sampled-level-set representation on the Serial backend. It is a reference analysis, not an optimization case. Sampled-domain design optimization, general sampled source and boundary maps, elasticity case loading, and arbitrary implicit geometries in the shared optimizer pipeline remain open.
