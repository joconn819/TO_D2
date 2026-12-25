# Separate stress and displacement constraints in 3D

The [cantilever case](../cases/elasticity-scoped-stress-displacement-3d.json)
uses a clamped box with independent compression and transverse traction
states. Compression compliance is the objective. The stress constraint
selects compression and the displacement-magnitude constraint selects the
transverse state. The density is shared across states. Each inequality has
its own bound, scale and total design derivative.

Set `load.aggregation` to `single`, name the objective in
`load.objective_case`, and name each constraint's state with `load_case`.
Omit load weights. The generated 3D box path supports one displacement
constraint and one KS stress constraint with MMA and fixed SIMP. Stress is
sampled at cell centers inside the normalized box `region`, in x-low,
x-high, y-low, y-high, z-low, z-high order. The KS value is the unnormalized
log-sum-exp of the sampled von Mises stresses divided by the KS parameter.
It bounds the sampled maximum from above. The region excludes the clamp and
load face in this example.

## Results

The 8×4×4 base run uses a 0.6 stress bound and a displacement bound of 44.
After 20 updates, Serial gives stress 0.585300 and displacement 12.4395.
The stress bound is close and the displacement bound is inactive.

The [tight case](../cases/elasticity-scoped-stress-displacement-tight-3d.json)
starts from the base raw design and sets bounds of 0.585 and 12.4.
After 80 updates, Serial gives stress 0.585000000000237 and displacement
12.4000000014. Compliance falls from 0.172407 to 0.169758 and the volume
fraction is 0.40000001. Both backends reach their iteration limit. The
active bounds establish feasibility to the reported tolerance, with a
small positive displacement residual. An independent finite-difference
projected Lagrangian estimate is 1.3e-6 on both backends. The fitted
nonnegative multipliers and two-step derivative checks are archived with
the run. This estimate applies to this discrete design.

Independent sparse Q1 reassembly checks initial and final responses within
8e-9 relative. The native stress adjoint passes finite differences on both
operator representations. Eight-update controls change the selected load,
bound or objective and verify a changed design. Reordering the loads leaves
the result unchanged to numerical tolerance. The largest Serial/CUDA raw
design difference is below 3e-11. The [archived evidence](../docs/assets/data/scoped-stress-displacement-3d-20261224/)
includes histories, raw designs, fields, independent checks and parity.

## Reproduction

With the repository's serialized builds and reference Python environment:

```bash
python3 tools/topd2.py run cases/elasticity-scoped-stress-displacement-3d.json --backend serial --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/scoped3d
build/reference-venv/bin/python benchmarks/check_scoped_stress_displacement_3d.py /tmp/scoped3d
python3 tools/topd2.py run cases/elasticity-scoped-stress-displacement-tight-3d.json --backend serial --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/scoped3d-tight
build/reference-venv/bin/python benchmarks/check_scoped_stress_displacement_3d.py /tmp/scoped3d-tight --case cases/elasticity-scoped-stress-displacement-tight-3d.json
python3 benchmarks/check_scoped_3d_controls.py --backend serial
build/reference-venv/bin/python benchmarks/check_scoped_3d_stationarity.py /tmp/scoped3d-tight/elasticity-scoped-stress-displacement-tight-3d.design.csv
python3 benchmarks/compare_scoped_3d_backends.py docs/assets/data/scoped-stress-displacement-3d-20261224
```

Repeat with `cuda` and `build/repo-cuda` for CUDA. The seed can be
regenerated from the base run using `benchmarks/make_scoped_3d_seed.py`.
These linear-elastic constraints cover the selected cell centers and point.
Compression buckling and continuum peak stress are outside this model.

## Shared stress state

The 3D optimizer now reuses the compression state when evaluating its stress
adjoint. The transverse state remains independent. When two response
adjoints select the same state, the existing separate evaluation remains
available. The 20-update example now requires 42 state solves instead of 63.
Serial histories and designs match the archived results exactly. The CUDA
maximum raw-design difference is 4.71e−11. Independent sparse reassembly
also passes for the tight example on both backends. No speedup is claimed
from these solve counts alone.

[Comparison and independent checks](../docs/assets/data/shared-stress-states-20261225/)

## Load isolation regression

The `scoped_load_isolation` CTest independently changes the compression
and transverse traction amplitudes in 2D and 3D. At the initial design,
changing compression leaves transverse displacement unchanged, and changing
transverse traction leaves compression stress unchanged. Halving transverse
traction halves its displacement. Both serialized builds and their
Serial/CUDA test configurations pass.

```sh
python3 tools/cmake_build.py build/repo-serial --parallel 1
ctest --test-dir build/repo-serial -R '^scoped_load_isolation$' --output-on-failure --parallel 1
```

The 2D scoped response CSV now also records `load_case` for each row,
including mixed stress and displacement constraints. Aggregate scopes use
`weighted_sum` or `worst_case`. The 3D CSV already includes the name.
The isolation regression checks these labels as well as the values.

## Full test suite

The serialized Serial suite ran 364 tests and the CUDA suite ran 601.
Each initially had two failures from the system Python lacking SciPy.
Both failed tests passed on rerun with the reference environment's
site-packages on `PYTHONPATH`. All other tests passed in the full runs.
Set `HWLOC_COMPONENTS=-gl` for the portable prototype on this host.

```sh
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
export PYTHONPATH="$PWD/build/reference-venv/lib/python3.14/site-packages${PYTHONPATH:+:$PYTHONPATH}"
ctest --test-dir build/repo-serial --output-on-failure --parallel 1
ctest --test-dir build/repo-cuda --output-on-failure --parallel 1
```
