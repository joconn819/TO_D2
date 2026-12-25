# Two separately scoped stress limits

The [cantilever case](../cases/elasticity-two-stress-scoped-2d.json) assigns
one regional KS von Mises limit to compression and another to transverse
traction. Compression compliance is the objective. Each limit has its own
sampling region, KS parameter, bound, scale and load selection. The loads
are solved separately. No objective weight scales either constraint.

This extension supports two stress inequalities plus volume for generated
2D plane-strain NAND cantilevers with MMA and assembled operators. The
existing stress-plus-displacement path remains available. MMA currently
supports three inequalities including volume. Each stress evaluation has
its own state and adjoint solve, so matching operators can incur extra work.

The 8×4, 80-update example reduces compression compliance from 7.67766
to 4.25399. Final compression and transverse KS values are 0.74827 and
1.36941 against bounds 1.08 and 1.8414. Volume is 0.4. The run reaches
its update cap. The initial design violates both stress bounds, and the
transverse history has a temporary normalized violation of 0.0144 after
the first update. The final design satisfies both sampled bounds. These
bounds cover the specified interior region and do not guarantee a
continuous peak stress or compression buckling resistance.

An independent Q1 calculation checks the initial and final values for each
scope. Finite-difference response gradients feed an independent primal MMA
subproblem, whose first design agrees within 2.83e−8 in maximum density
difference. Reversing load and constraint order and changing only the
transverse support check scope isolation. A control omitting the second
constraint checks its effect on the first update.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build/reference-venv/bin/python benchmarks/check_two_scoped_stresses.py --backend serial --executable SERIAL/topd2 --output /tmp/two-stress-serial
build/reference-venv/bin/python benchmarks/check_two_scoped_stresses.py --backend cuda --executable CUDA/topd2 --output /tmp/two-stress-cuda
ctest --test-dir BUILD -R two_scoped_stresses_case --output-on-failure --parallel 1
```

[Serial checks](../docs/assets/data/two-scoped-stresses-20261224/serial-checks.json)
· [CUDA checks](../docs/assets/data/two-scoped-stresses-20261224/cuda-checks.json)
· [Final summary](../docs/assets/data/two-scoped-stresses-20261224/elasticity-two-stress-scoped-2d.optimization.json)
· [Constraint history](../docs/assets/data/two-scoped-stresses-20261224/elasticity-two-stress-scoped-2d.response-constraints.csv)
