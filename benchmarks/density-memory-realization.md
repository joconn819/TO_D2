# In-memory density realization

The case runner supports `outputs.density_field=none` with realization enabled.
The application returns the final physical density in memory through a
structured stdout record. The runner constructs the same regular grid used by
the saved-field pipeline and passes it to the existing geometry validation and
solid reanalysis. No density VTU is written. Robust projection supplies the
intermediate physical field. The Gmsh L-bracket already uses its active-cell
values and centers directly.

The memory transfer is enabled only when needed. It constructs a temporary
structured triangulation and a reordered density vector. Python also holds the
serialized and decoded field during transfer, so this mode has a memory cost.
The ordinary optimization-only path skips this work.

## Verification

Run the serialized build and test under the repository memory cap.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
cmake --build build/repo-serial --parallel 1 --target topd2
ctest --test-dir build/repo-serial --output-on-failure -R '^density_memory_realization$'
```

The test compares every cell against the saved VTU with an absolute tolerance
of 6e-8, allowing for the VTU writer's Float32 values. It checks byte-identical
profiles or voxel masks, STL, realization records, and solid reanalysis.
It also checks that the no-density run writes no VTU. The six cases cover
2D/3D cantilever elasticity and heat, plus half- and full-MBB elasticity.
The cantilevers use 15 updates, heat uses four, and MBB uses the existing
convergence settings. These are integration checks. Large-tier resource and
convergence qualification remains open.

The focused realization, runner and schema tests also pass. A schema error
message was corrected to match the existing serial-backend test.
