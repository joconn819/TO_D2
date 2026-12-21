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
The native CPU matrix-free operator, Q2 matrix-free operators and additional
bounds remain open.
