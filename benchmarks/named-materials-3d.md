# Named materials in generated 3D regions

Generated 3D heat and cantilever elasticity cases support named material
properties on design and fixed-solid regions. The default material applies
to unassigned cells and the numerical floor in keep-outs. Material entries
supply conductivity or Young's modulus and Poisson ratio. The
[assembled variable-ratio path](variable-poisson-3d.md) supports distinct
elastic Poisson ratios. Region bounds must align with cell
faces. The existing design-only volume convention and density filter apply.

The supported optimizers are OC and MMA. A bounded
[regional solid reanalysis](regional-solid-3d.md) preserves material
assignments after voxel realization. Projection, regularization and imported
meshes remain outside this slice.
Validation rejects unsupported combinations.

## Verification

The [heat](../cases/heat-named-materials-3d.json) and
[elasticity](../cases/elasticity-named-materials-3d.json) cases use default
property 1, design material 2 and fixed-solid material 4. Independent Q1
reanalysis uses the exported Float32 density and assigned cell properties.
Uniform scaling controls cover OC and MMA. Portable and assembled histories
are compared on both backends. The largest independent compliance gap is
1.52e−8. The [archive](../docs/assets/data/named-materials-3d-20261220/)
contains run histories, region maps, solver traces and executable hashes.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 tests/check_named_materials_3d.py \
  --physics heat --executable build/repo-serial/projection-bin/topd2 \
  --backend serial --reference
```

Repeat for elasticity and CUDA. The reference flag requires NumPy and SciPy.
