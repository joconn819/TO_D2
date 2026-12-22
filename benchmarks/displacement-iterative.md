# Iterative and Q2 displacement projection

The generated 2D cantilever supports projected-displacement objectives and
constraints with a portable Q1 matrix-free CG state and adjoint. The portable
path copies the state before solving the adjoint and evaluates the cellwise
cross energy for the sensitivity. Assembled Q2 with CG-Jacobi also supports
the objective.

The 16×8 cases use a relative true-residual tolerance of 1e−10. Serial and
CUDA histories agree within 2e−13 scaled across the three cases. Independent
Q1 responses verify the portable runs. An independent tensor-product Q2
assembly checks the objective, state residual and directional derivative
with three-point quadrature on each axis. The largest Q2 response discrepancy
is 3.8e−9 relative, including VTU rounding. The largest reference directional
error is 2.7e−8. The five-update objective runs and twelve-update constraint
runs remain bounded integration checks.

Run each case using `tools/topd2.py run` with the corresponding backend
executable. Use `benchmarks/displacement_q2_reference.py` for the Q2 case,
`benchmarks/check_displacement_objective.py` for the Q1 objective, and
`benchmarks/check_displacement_constraint.py` with the VTU and summary for
the Q1 constraint. Compare histories using
`python3 benchmarks/check_displacement_backends.py CASE SERIAL_DIR CUDA_DIR`.
Reference scripts require NumPy and SciPy. Set `OPENBLAS_NUM_THREADS=1`.

[Evidence](../docs/assets/data/displacement-iterative-20261221/).

## Native and Q2 matrix-free extension

The generated plane-strain cantilever now accepts displacement projection
and magnitude as MMA objectives or bounds with both host matrix-free
implementations. The state and point adjoint share the same stiffness,
operator and preconditioner within each evaluation. The magnitude direction
uses the solved state. Its zero-displacement subgradient is zero.

The sweep covers 40 Serial and 12 CUDA-backend runs on 16×8 cells.
The native deal.II CPU operator is Serial Q1 with CG, Jacobi or geometric
multigrid. The other host operator uses Q1 and Q2 with CG or Jacobi.
Its CUDA-backend runs still solve the FE equations on the host. The portable
Q1 and assembled controls use Jacobi. Match each history to the assembled
control **of the same degree**. All objectives stop at five updates and
all bounds stop at twelve, with a 40% volume budget.

| Response | Q1 final | Q2 final | CPU Q1 CG iterations | Jacobi | Multigrid |
| --- | ---: | ---: | ---: | ---: | ---: |
| Projection objective | 21.18685 | 22.04238 | 4,035 | 998 | 140 |
| Projection bound | 29.66189 | 31.62920 | 6,424 | 2,200 | 341 |
| Magnitude objective | 21.18685 | 22.04238 | 4,030 | 997 | 140 |
| Magnitude bound | 29.81391 | 31.85395 | 8,391 | 2,794 | 361 |

Values are unscaled. The centerline objectives coincide by symmetry.
The magnitude bound uses a different point at 70% height. Both limits
are 60 and become slack. Iterations include state and adjoint work.
The counts do not measure elapsed time or establish convergence.

The maximum true residual over 988 solves is below 1e−10. The maximum
scaled history difference is 2.87e−11, and the largest VTU density gap
is 5.97e−8. Independent initial and final Q1/Q2 point responses agree
within 2.83e−8 relative. Centered differences check the reference Q2
adjoints to 2.62e−8 scaled. The history comparison tests how the native
optimizer uses those responses and gradients.

Run from the repository root with the reference environment installed.

```sh
export OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 benchmarks/run_displacement_matrix_free.py /tmp/dispmf
build/reference-venv/bin/python benchmarks/check_displacement_matrix_free.py /tmp/dispmf
```

Alternatively extract the [cases, histories, solves and fields](../docs/assets/data/displacement-mf-20261222/runs.tar.gz)
into the checker directory. [Full checks](../docs/assets/data/displacement-mf-20261222/checks.json).
