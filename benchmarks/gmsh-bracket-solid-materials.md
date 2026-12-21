# Regional material realization on the L-bracket

The 40×40 true-notch bracket assigns 77 GPa and ν = 0.26 to the foot,
and 63 GPa and ν = 0.24 to the upright. The case performs up to 100
MMA updates, thresholds the filtered density at 0.5, preserves the named
support and load attachments, and exports the planar profile and STL.

The sharp Q1 reanalysis reads the same physical group properties as the
density solve. Its sampled von Mises stress uses all retained-cell Gauss
points. This differs from the optimization KS sampling region. The result
has 431 retained cells, compliance 110.4111 and sampled peak stress
16.0783 MPa. Both backends reached the iteration limit.

Independent SciPy assembly agrees within 1.5e−11 relative for compliance
and sampled stress. The free residual is 1.3e−12. On the same mask, a
uniform 70 GPa, ν = 0.25 control gives compliance 108.3471. The regional
result is 1.90% higher. Native uniform controls also agree with SciPy.

A separate 20×20 candidate at threshold 0.5 was rejected because its
profile had a point contact or non-manifold vertex. Its density and history
are archived under `rejected-20`. No solid result is claimed for that
candidate. The geometry validation remains in force.

The [evidence archive](../docs/assets/data/gmsh-bracket-solid-materials-20261221/)
contains both runs, compressed STL files, and reference checks. These are
grid-aligned sharp Q1 results. They do not establish mesh-converged peak
stress or qualify a manufactured part. Imported 3D material realization
remains open.

## Reproduce

```bash
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
export LD_LIBRARY_PATH=/home/justin/.local/cuda-13.3/lib64:${LD_LIBRARY_PATH:-}
python3 benchmarks/make_l_bracket_material_mesh.py --n 40
python3 tools/topd2.py run cases/l-bracket-40x40-regional-realization.json \
  --backend serial --executable build/repo-serial/projection-bin/topd2 \
  --output-dir /tmp/bracket-solid
build/reference-venv/bin/python benchmarks/l_bracket_material_solid_reference.py \
  /tmp/bracket-solid --executable build/repo-serial/projection-bin/topd2
```
