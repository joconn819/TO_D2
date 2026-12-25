# Separate compression and transverse loads in 3D

The [generated cantilever](../cases/elasticity-compression-transverse-3d.json)
uses two independent Cartesian traction vectors on the same clipped
end-face patch. The compression vector is (-1, 0, 0) and the transverse
vector is (0, -1, 0). Each has a resultant magnitude of 0.12 on the 2×1×1
box. The objective selects compression compliance and the displacement
constraint selects the transverse state. No weights are required.

For a named 3D load, specify `traction_vector` with three components and
`patch` with normalized center and width in y and z. The existing
`vertical_traction` form remains supported. Specify one form per load.
Use `load.aggregation=single`, `load.objective_case`, and the constraint's
`load_case` to select the states independently.

## Verification

On 8×4×4, eight updates reduce compression compliance from 0.652960 to
0.234783. Transverse displacement decreases from 46.8010 to 19.5334 against
a bound of 44. Final volume is 0.395757 against 0.4. The displacement bound
is inactive at the final iterate. The run ends at its update limit.

A separate one-update test uses a tighter bound of 31.5. Switching the
constraint to compression changes the exported density by up to 0.18016.
Switching the objective to transverse changes it by 0.01755. Reordering
or reweighting the named loads leaves the density unchanged. The tight
first update has a positive nonlinear residual of 0.07150, so it does not
demonstrate nonlinear feasibility.

Independent Q1 assembly checks both force resultants, load compliances,
and the selected displacement. Response errors are below 2e−8 relative
on Serial and CUDA. Exported fields agree at Float32 precision.

This 3D path supports one displacement constraint with fixed SIMP and
MMA. A 3D stress constraint remains unsupported on this path. The
[2D example](scoped-compression-transverse.md) supports a compression
KS stress constraint alongside the transverse displacement constraint.

[Serial evidence](../docs/assets/data/compression-transverse-3d-20261224/serial/)
· [CUDA evidence](../docs/assets/data/compression-transverse-3d-20261224/cuda/)

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
build/reference-venv/bin/python benchmarks/check_named_displacement_3d.py \
  /tmp/compression-transverse-serial --run serial \
  --case cases/elasticity-compression-transverse-3d.json
```
