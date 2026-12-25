# Independent Q2 reference for the optimized half-MBB field

## Scope and classification

This check independently evaluates the final cell-density field from
[`cases/mbb-optimized-q2-60x20.json`](../cases/mbb-optimized-q2-60x20.json).
It fills the Q2 response-reference gap in the academic benchmark crosswalk. It
does not independently optimize the topology, reproduce a published Q2
optimizer trajectory, or qualify the thresholded solid.

The case uses the 3×1 half-MBB domain, 60×20 constant-density cells, Q2
plane-stress elasticity, Young's modulus 1, Poisson ratio 0.3, SIMP exponent 3,
stiffness ratio floor `1e-9`, downward unit point load at `(0,0)`, horizontal
displacement fixed along `x=0`, and a vertical roller at `(3,1)`. The density
field is read from the archived Q2 VTU as cell data and assembled independently
in NumPy/SciPy. The reference does not call deal.II or TO_D2 model code.

## Independent implementation

[`mbb_q2_reference.py`](mbb_q2_reference.py) builds nine-node tensor-product
Q2 quadrilateral stiffness matrices with 3×3 Gauss-Legendre quadrature and the
plane-stress constitutive matrix. It assembles a SciPy sparse matrix using the
cellwise modulus
`E(ρ) = 1e-9 + (1 - 1e-9) ρ³`, applies the stated point load and supports,
and solves the free system with `scipy.sparse.linalg.spsolve`. It reports the
compliance, free-DOF residual, support reactions, force imbalance, and mean
cell density.

The check is deliberately bounded to the archived 60×20 field (9,922 Q2
displacement DoFs). It uses one process and one sparse direct solve; no
optimizer loop or refinement ladder is run.

## Result

| Metric | Independent Q2 | Archived application |
|---|---:|---:|
| Displacement DoFs | 9,922 | 9,922 |
| Compliance | 226.6102864902402 | 226.6102865495977 |
| Mean density | 0.5000000002540144 | 0.5000000000000012 |
| Relative free residual | 3.64e-12 | optimization trace reports constrained-system solve residual max: 4.57e-12 |
| Vertical support reaction | 0.9999999999896119 | not recorded in the optimization summary |
| Relative vertical force imbalance | 1.04e-11 | not recorded in the optimization summary |

The independent output is archived at
[`docs/assets/data/mbb-optimized-q1-q2-60x20/q2/independent-reference.json`](../docs/assets/data/mbb-optimized-q1-q2-60x20/q2/independent-reference.json).
Independent and application compliance differ by `5.94e-8` absolute
(`2.62e-10` relative), well inside the predeclared `1e-8` relative response
gate. The mean density differs by about `2.54e-10`, consistent with reading
the exported Float32 cell field. The independent free-equilibrium and force
balance residuals are below `1e-8`. The archived optimization output does not
record a fixed-field application reaction check; the solver residual in its
trace is a constrained-system residual and is reported separately.

## Reproduction

Install the NumPy/SciPy requirements. Reading the checked-in VTU also needs VTK
Python bindings; alternatively provide an `.npy` density array in `[y, x]`
order.

```sh
python3 benchmarks/mbb_q2_reference.py \
  docs/assets/data/mbb-optimized-q1-q2-60x20/q2/density.vtu \
  --output build/mbb-q2-independent-reference.json
```

The focused test is `tests/test_mbb_q2_reference.py`; it is registered as
`mbb_q2_independent_reference` in the root `CMakeLists.txt`. CTest reports a
skip when its selected Python lacks NumPy, SciPy, or VTK. The reference virtual
environment used for this run passes the full check.

## Limits

This confirms the Q2 fixed-density PDE response for one archived optimized
field. It does not provide an independent optimizer reference, establish
mesh-converged compliance, or compare realized-solid performance. The published
Top88 reference remains the Q1 optimization comparison; this Q2 evaluator is a
project-level independent finite-element check.

## Three optimized design meshes

The 60×20, 90×30 and 120×40 Q2 cases share the 3×1 geometry, physical
filter radius 0.075, volume 0.5, SIMP p=3 and 0.01 change tolerance.
All reach the change tolerance before the 500-update cap.

| Mesh | Updates | Native compliance | Independent relative error | Change from previous |
|---|---:|---:|---:|---:|
| 60×20 | 205 | 226.610287 | 2.62e−10 | — |
| 90×30 | 272 | 224.081887 | 5.54e−9 | −1.116% |
| 120×40 | 341 | 224.766792 | 1.41e−10 | +0.306% |

The two new native runs took 80.87 s and 200.23 s, with peak RSS
162,848 and 225,596 KiB under the 4 GiB cap. These are single timings.
The response changes are nonmonotone. A change-tolerance stop does not
establish stationarity, and these optimized fields do not establish a
mesh-independent topology.

The [archive](../docs/assets/data/mbb-q2-refinement-20261224/) includes
the new cases' fields, histories, independent checks and timing records.
Reproduce the comparison with:

```sh
d=docs/assets/data/mbb-q2-refinement-20261224
q=docs/assets/data/mbb-optimized-q1-q2-60x20/q2
python3 benchmarks/check_mbb_q2_refinement.py \
  --pair "$q/summary.json" "$q/independent-reference.json" \
  --pair "$d/90/mbb-optimized-q2-90x30.optimization.json" "$d/90/reference.json" \
  --pair "$d/120/mbb-optimized-q2-120x40.optimization.json" "$d/120/reference.json"
```

## Published nine-node comparison

James, Hansen and Martins, [Structural topology optimization for multiple
load cases using a dynamic aggregation technique](https://doi.org/10.1080/03052150902926827),
Engineering Optimization 41 (2009), 1103–1118, describes nine-node quadratic
elements for its half-MBB example. Its Table 1 reports a refinement sequence
using weight penalization. The reported initial compliance is 5.76e6 at
volume fraction 0.400 and the third refinement reports 5.90e6 at 0.377.

The published sequence changes the density-to-weight mapping and refines
the analysis mesh between optimization stages. Its dimensional load and
compliance scale differ from the normalized project cases. The present
fixed-SIMP, density-filtered Q2 runs therefore cannot be ranked directly
against those values. A numerical reproduction would require matching the
weight mapping, geometry, load scale, refinement schedule and stopping
criterion. The project Q2 checks above remain independent numerical
verification of the project's own cases.
