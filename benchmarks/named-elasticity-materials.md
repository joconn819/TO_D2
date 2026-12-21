# Named elastic materials in generated 2D regions

Generated 2D NAND cantilever compliance cases can assign named Young's
moduli to design and fixed-solid regions. Each table entry supplies
`young_modulus` and `poisson_ratio`. Unassigned cells use the default material.
See [the example](../cases/elasticity-named-materials-2d.json).

The assigned modulus scales the SIMP or RAMP stiffness and its floor.
Fixed solids use the full modulus. Keep-outs retain the default numerical
floor and cannot reference a material. Region boundaries align with cell
faces. Existing density filtering and design-only volume accounting apply.
The resolved case and region map record assignments.

OC, MMA and GCMMA are supported. The [variable-ratio path](variable-poisson-2d.md)
supports assembled 2D plane strain. [Planar solid reanalysis](regional-solid-2d.md)
preserves the assignments. [3D cases](named-materials-3d.md) use the same
table with a shared Poisson ratio. Imported meshes remain open.

## Verification

The 8×4 example uses default modulus 1, design modulus 2 and fixed-core
modulus 4. Independent plane-strain Q1 reanalysis of the exported Float32
density agrees within 1.03e−8 relative compliance on both backends.
Uniform-material controls cover all three optimizers. Portable and assembled
operators are compared on the heterogeneous case.

The [archive](../docs/assets/data/named-elasticity-materials-20261220/)
contains histories, resolved cases, region maps, solver traces and binary
hashes.

## Reproduce

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 tests/check_named_elasticity_materials.py \
  --executable build/repo-serial/projection-bin/topd2 --backend serial --reference
```

The reference flag requires NumPy and SciPy. Repeat with the CUDA executable
and backend using the configured CUDA runtime library path.
