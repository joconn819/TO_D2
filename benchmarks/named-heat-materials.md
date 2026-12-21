# Named thermal materials in generated 2D regions

Generated 2D NAND heat compliance cases can assign a named conductivity to
design or fixed-solid regions. The top-level `material` remains the default
for unassigned cells. The optional `material_table` maps names to positive
`thermal_conductivity` values in the case's consistent units. A region
references a table entry through its `material` field. See
[the example](../cases/heat-named-materials-2d.json).

Each design cell applies its assigned conductivity to both the SIMP or RAMP
solid value and the proportional conductivity floor. Fixed solids use the
full assigned conductivity. Keep-outs retain the default numerical floor and
cannot reference a material. Region bounds must align with mesh faces.
Density filtering follows the existing region convention, including fixed
values in filter neighborhoods. The volume bound counts design cells only.
Resolved cases and domain-region output record the material assignments.

The supported scope is generated 2D heat compliance with OC, MMA or GCMMA.
Material-aware solid realization, imported meshes remain open. [3D cases](named-materials-3d.md)
use the same material table.
[Elasticity tables](named-elasticity-materials.md) support a shared Poisson ratio. Validation rejects these combinations.

## Verification

The 8×4 case uses default conductivity 1, design-alloy conductivity 2 and
attachment conductivity 4. It completes 20 updates on Serial and CUDA.
Independent NumPy/SciPy Q1 assembly of the exported final density agrees
within 1.17e−8 relative compliance. The maximum backend objective-history
gap is 5.23e−14. Native tests also check directional gradients and uniform
conductivity scaling. Separate uniform-material controls cover OC, MMA and
GCMMA on both backends.

The [archive](../docs/assets/data/named-heat-materials-20261220/) contains
the resolved cases, region maps, histories, solver traces and executable
hashes. The independent comparison uses exported Float32 densities.

## Reproduce

Build `topd2` and `test_heat_optimization` serially under the 4 GiB cap.
With the reference dependencies installed, run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 tests/check_named_heat_materials.py \
  --executable build/repo-serial/projection-bin/topd2 --backend serial --reference
```

Repeat with the CUDA executable and `--backend cuda` using the configured
CUDA runtime library path. The `--reference` flag requires NumPy and SciPy.
