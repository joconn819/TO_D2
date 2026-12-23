# One density field under two support conditions

The [native A/B case](../cases/elasticity-native-ab-2d.json) passes the
two limits on its specified 8×4 cell-center discretization. **The same
field fails a denser stress check and both limits fail on a refined mesh.**
This example tests how cases and adjoints are assigned. It does not
qualify the coarse design for a physical stress limit.

![Clamps, traction directions, stress sample locations and displacement point on the same 8 by 4 density field, followed by the two constraint histories](../docs/assets/data/native-ab-20261222/history.png)

Darker cells contain more material. The thick edge is clamped in both
directions. Dots mark the eight stress samples in A and the displacement
point in B. Both loads use the middle half of the indicated edge.

## Reproducing the load definitions

The problem uses the dimensions and consistent units of the
[dense SLSQP reference](elasticity-ab-supports.md). The 2×1 rectangle
has unit thickness, Young's modulus 1, Poisson ratio 0.3 and plane-strain
Q1 elements. The density filter radius is 0.35, SIMP exponent 3 and
stiffness floor 0.001. Both states share one 40% volume inequality.

- A fixes the left edge and applies traction (0, −1) to the right.
  Only A contributes to compliance. Its KS upper bound is 2.05.
- B fixes the bottom and applies traction (1, 0) along the top.
  Its point displacement magnitude at (2, 1) must stay below 65.
  The native case uses normalized coordinates (1, 1).
- Each load specifies a full `support` edge and a different
  `traction.side`. The choices are `left`, `right`, `bottom`, and `top`.
  The range increases in the positive tangential coordinate from 0 to 1,
  including partial edge segments. The vector uses global x and y.
  The two 0.5 weights do not enter either named limit or the single
  objective. Use `validate --explain` to inspect the physical ranges.
- The stress `region` contains normalized x and y intervals in that order.
  The solver includes a cell when its center lies inside the closed box.
  The optional `sampling` chooses `cell_centers` or the default
  `state_solver_quadrature_points` within each selected cell.
  The KS value is log of the sum of exp(3σ) divided by 3. The rate
  matches the reference's 30/10. This aggregate bounds the selected
  samples only. All cells contribute to the stiffness derivative.

Explicit support faces require a generated 2D assembled NAND cantilever
with named loads and OC, MMA or [volume-only GCMMA](gcmma-loads.md),
without domain regions or realization.
The two limits together require MMA. Each evaluation uses separate
operators for the 80 and 72 free state degrees of freedom. Two state
solves and two adjoints suffice. Only the stress adjoint uses A and only
the displacement adjoint uses B.

## What passes and what fails

| Evaluation | A compliance | A regional KS | B magnitude | Volume fraction |
| --- | ---: | ---: | ---: | ---: |
| Uniform start | 127.21184 | 2.06597 | 27.46576 | 0.400000 |
| First change ≤ 0.01, update 27 | 59.61106 | 2.03037 | 64.99479 | 0.399992 |
| Fixed budget, update 80 | 59.50909 | 2.04987 | 64.97427 | 0.399826 |

The 80-update run includes nine stress and six displacement violations
above a normalized tolerance of 1e−5, including the starting design.
Peak overruns were 0.78% and 3.21% respectively. Change first fell to
0.00818 at update 27 and later returned to the 0.1 move limit. It was
0.06354 at update 80. Neither stopping rule establishes stationarity.
The earlier dense SLSQP reference reached compliance 59.067.

The independent replay reads the exported physical density. It assigns
the parent value to all four children on refinement, with no second
filter or optimization. The same load resultants, support locations,
region and corner point apply to all rows.

| Analysis mesh | Samples in region | Largest sample | KS at rate 3 | B magnitude |
| --- | ---: | ---: | ---: | ---: |
| 8×4, centers | 8 | 1.83508 | 2.04987 | 64.97427 |
| 8×4, 2×2 Gauss | 32 | 2.28768 | 2.65260 | 64.97427 |
| 16×8, centers | 32 | 2.13657 | 2.64052 | 70.22477 |
| 16×8, 2×2 Gauss | 128 | 2.91271 | 3.29049 | 70.22477 |

The unnormalized KS sum grows with sample count. Even the largest
individual Gauss sample exceeds the limit on both meshes. Starting
from uniform density with the original bounds and Gauss samples on
either grid, MMA rejects the move as infeasible. This does not prove
the full nonlinear problem infeasible. A separate one-step control
with a 2.6 Gauss limit checks sample selection only.

## Independent checks

The verifier restricts a separately assembled 3D Q1 element to plane
strain, integrates the tractions and solves each support condition in
isolation. It checks the initial and exported responses within 2e−6
scaled error, normalized histories, load bindings, and counts and true
residuals of all linear solves. Reversing the loads and constraints
preserves the design. Moving B's clamp to the right fixes the corner
probe at zero and leaves A unchanged at uniform density. Another
control clips an inclined traction to [0.11, 0.61] on the top edge.

The first-update checks difference all 32 variables through the filter
and solve the primal reciprocal model with SLSQP. Tightening the limits
to 1.94 and 27 activates both model constraints and volume. The design
agrees with the native dual step within 5.6e−8. Its reanalyzed stress is
1.96598, a 1.34% violation of that tighter bound. The separate dense
reference also checks each adjoint against directional differences
and isolated solves.

## Backend comparison

Each backend completed eight cases with 484 recorded linear solves and
rejected the same two infeasible moves. The maximum scaled discrepancy
against independent endpoint responses was 7.11e−8. All exported fields
match between Serial and CUDA. The full 80-update trajectory misses the
strict 1e−10 comparison tolerance, with maximum scaled design-change
difference 9.17e−10. The 27-update trajectories agree within 1.84e−12.

The 80-update runs took 1.88 s on Serial and 41.94 s on CUDA, including
the runner. Peak process RSS was 66.3 and 283.4 MiB respectively. The
optimizer update alone took 1.46 and 41.18 s. The assembled direct
solves use the CPU on both runs. These timings describe the 32-variable
case and do not measure device-resident FE performance.

The [run archive](../docs/assets/data/native-ab-20261222/runs.tar.gz)
includes the input variants, fields, solver histories, move failures
and measurements. See the [backend differences](../docs/assets/data/native-ab-20261222/backends.json)
and [independent replay](../docs/assets/data/native-ab-20261222/serial/checks.json).

## Reproduction

Use the reference Python environment with NumPy and SciPy. Matplotlib
is needed only for the plot. The dense check is capped at 128 cells.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
python3 tools/topd2.py validate cases/elasticity-native-ab-2d.json --explain
for b in serial cuda; do
  build/reference-venv/bin/python benchmarks/check_native_ab.py /tmp/ab-$b --run $b
done
build/reference-venv/bin/python benchmarks/check_native_ab.py /tmp/ab-serial --compare /tmp/ab-cuda
build/reference-venv/bin/python tests/check_elasticity_ab_supports.py
PYTHONPATH=build/plot-deps build/reference-venv/bin/python benchmarks/plot_native_ab.py /tmp/ab-serial /tmp/history.png
```
