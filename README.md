# TO_D2

TO_D2 is a research code for topology optimization with deal.II finite elements
and Kokkos portable kernels. The current prototype includes end-to-end 2D
elastic cantilever and heat optimization cases, plus 3D elastic cantilever and
heat volume-to-sink cases. They use SIMP, selectable density mappings, and
volume-constrained OC and MMA updates. A narrow Serial 2D Q1 SAND_SQP pilot is
available for heat and plane-strain elasticity. A small ESO execution path and
sampled KS maximum-stress inequality are also implemented for 2D elasticity
cantilevers. BESO remains an experimental binary-update prototype for
single-load 2D cantilevers and has not produced a qualified design. See
[PLAN.md](PLAN.md) for the staged roadmap, evidence, and remaining work.

Named heat and elasticity loads support weighted sums. In 2D and 3D heat
and generated 2D NAND cantilevers, `load.aggregation` can also select
`worst_case`. This uses the largest unweighted response and its gradient,
with the first declared case winning an exact tie. Supply positive weights
that sum to one for the weighted control. Heat loads can each override the
shared x_min sink patch. Assembled generated 2D and 3D heat cases also
accept [signed boundary fluxes](benchmarks/heat-boundary-flux.md).

A generated 2D cantilever can minimize one load's compliance with
`load.aggregation` set to `single` and `load.objective_case` set to its
name. With assembled NAND MMA the shared volume budget can accompany a
point displacement and a quadrature-sampled KS von Mises limit. Each
constraint can name its own `load_case` or use `load_aggregation` set to
`worst_case` or `weighted_sum`. See the [two-load examples and limits](benchmarks/elasticity-load-scopes.md).
Point projection and magnitude can also be [objectives or bounds with
matrix-free solvers](benchmarks/displacement-iterative.md). Single-load
thermal compliance supports a regional mean-temperature upper bound in
both dimensions.

For 2D heat cases on generated rectangles, `load.sampled_source` can name a
case-relative CSV grid of nonnegative values. The solver bilinearly
interpolates the samples over the physical rectangle and adds them to the
uniform heat source and any named source regions. The runner copies the CSV
beside the resolved case so archived runs can be replayed. Inputs are limited
to 4,096 samples and 256 KiB. Generated boxes support 3D sampled sources
using z-layered grids and trilinear interpolation. See [`cases/heat-sampled-source-2d.json`](cases/heat-sampled-source-2d.json)
for a CPU/CUDA integration example and the [results page](https://joconn819.github.io/TO_D2/results.html#sampled-heat-source-2d)
for its no-sample control comparison.

The project overview, detailed roadmap, and gallery of recent 2D/3D optimization
solves are published on [GitHub Pages](https://joconn819.github.io/TO_D2/).

Finite-element assembly and state solves currently run on the CPU. Elasticity
supports assembled operators and matrix-free iterative paths: a host FEValues
operator for cantilevers in 2D and 3D, plus native deal.II MatrixFree for 2D
elastic cantilevers on Serial. Heat supports assembled direct and iterative
solves and matrix-free CG-Jacobi in both dimensions. The design filter,
sensitivity transpose, and OC/MMA updates can run with Kokkos Serial or CUDA,
so CUDA accelerates those repeated design kernels rather than the finite-element
solve.

Cases select `optimization.design_filter` as `identity`,
`one_field_sensitivity`, `two_field_density`, or `three_field_projected`;
two-field density filtering remains the default. Identity mode sets
`filter_radius` to zero and passes density and gradients through unchanged.
The one-field mode applies
`H(x * gradient) / max(x, x_min)` while using the raw design as physical
density. Three-field mode applies smooth Heaviside projection after filtering
and differentiates through the projection and transpose filter. Select
`optimization.projection_mode: robust_three_field` with
`optimization.projection_threshold_offset` to use the eroded field for the PDE,
the dilated field for the volume constraint, and the intermediate field for
regularization. With this mode, `outputs.projection_field` selects `eroded`,
`intermediate` (default), or `dilated` for the final VTU, gray fraction and
solid extraction. The same selection applies to in-memory realization.
See the [field checks](benchmarks/projection-output-fields.md).
Given center threshold `eta` and offset `delta`, the
eroded, intermediate, and dilated thresholds are `eta + delta`, `eta`, and
`eta - delta`. The default `single` mode uses one field for both PDE and volume.
Beta continuation and move-limited physical-volume correction are covered by
Serial/CUDA tests. See [PLAN.md](PLAN.md) for the mapping contract and remaining
work.

The C++ solver adapter in `Solvers/LinearSolver.hpp` provides sparse direct,
unpreconditioned CG, CG-Jacobi, and CG-SSOR methods with residual diagnostics
and reusable setup for multiple right-hand sides. The native CPU
MatrixFree elasticity path supports CGMG in 2D and 3D. Cases can select the solver and tolerances. For
iterative heat solves, `operator_representation: matrix_free` applies the Q1
cell operator during each multiply and uses a diagonal preconditioner; the
current matrix-free path supports homogeneous Dirichlet conditions on the
generated uniform mesh.
For elasticity cantilevers, `operator_representation: matrix_free_cpu`
selects the native deal.II `MatrixFree`/`FEEvaluation` operator on the
Serial backend. CG, CG-Jacobi and CGMG are available for Q1. CGMG requires
`nx=2*ny` and a power-of-two `ny >= 2`, with `nz=ny` in 3D.
The 3D multigrid pilot checks response parity and solver work against
CG-Jacobi. See [the report](benchmarks/elasticity-multigrid-3d.md) for
measured limits and scale results.
Generated structured cases can select `mesh.refinement_level` (0 through 6).
Each level doubles the subdivision count on every active axis while preserving
physical extents and physical filter radius. Resolved cases report both the
input counts and `mesh.effective_subdivisions`; 2D attachment ranges expand to
preserve their physical boundary segment. Python validation and the compiled
CLI enforce conservative cell-count caps based on dimension and direct versus
iterative solver. This is uniform structured h-refinement only: local/adaptive
h-refinement, p-refinement, hp refinement, and transfer between changing meshes
remain planned. CPU/CUDA smoke cases cover elasticity and heat in both
2D/3D; see the [refinement artifacts](docs/assets/data/uniform-h-refinement/).
They verify wiring and parity, not convergence.

Each optimization result includes an iteration history with compliance,
physical volume fraction, and maximum design change. The history can be written
to CSV with `write_elasticity_optimization_history_csv`. The final filtered
density field is included in the result and can be exported as cell data in
VTU with `write_elasticity_density_vtu`. The run summary also reports
`gray_fraction`, the share of physical-density cells strictly between 0.1 and
0.9; values at either threshold count as solid or void for this metric.
Set `optimization.change_tolerance` to a positive value to stop when the
maximum design change reaches that tolerance. This stopping rule is supported
for elasticity and heat in 2D and 3D; zero disables it. The optimization summary
and scale manifest record whether the run stopped at the tolerance or at its
iteration limit.
`optimization.minimum_density` sets the lower bound for the design density in
both physics and dimensions. For elasticity, `optimization.minimum_stiffness_ratio` sets the ersatz material
stiffness relative to solid stiffness. Heat uses the separate
`optimization.minimum_conductivity_ratio` for its conductivity floor. Both
options default to `1e-3`; each is validated only for its matching physics.
SIMP continuation is selected with `optimization.penalty` as the starting
exponent, `optimization.penalty_final` as the ending exponent, and
`optimization.penalty_continuation_iterations` as the number of iterations
over which to interpolate linearly. The default has no continuation and keeps
the exponent at 3. History CSV files record the active exponent and gray
fraction alongside objective, physical volume fraction, and design change at
every iteration.

SIMP and RAMP material interpolation are case-selectable for elasticity and
heat optimization in 2D and 3D. The case option
`optimization.material_interpolation` selects the law; SIMP uses the existing
penalty and continuation options, while RAMP uses `optimization.ramp_parameter`,
`ramp_parameter_final`, and `ramp_parameter_continuation_iterations` for its
linear schedule. Smooth Heaviside projection is also selectable through the
three-field mapping, with a beta schedule and physical-volume enforcement. The
Robust projection is a selectable 0–1 design control, independent of optimizer
and filter choices. Selectable gradient, double-well, and combined phase-field
regularization can add interface or grayness penalties to the objective, with
weight and length scale set per case. Regularization gradients pass through the
selected projection and density-filter transpose; Serial/CUDA finite-difference
tests and model tests cover 2D/3D elasticity and heat. Regularization schedules
and broader benchmark comparisons remain planned.
See the binary-design section in [PLAN.md](PLAN.md) for implementation order
and verification goals.

## Fixed-density reference runs

Set `"run_mode": "fixed_density_reference"` and `optimization.iterations` to `0` to evaluate the initial density once without an optimizer update. The configured volume fraction defines the uniform initial density. This mode supports direct and iterative solver comparisons; see the cases matching `cases/fixed-density-*` and `benchmarks/fixed-density-reference-2d.md`.

## CPU and NVIDIA GPU builds

Build Kokkos as a shared library with both Serial and CUDA enabled, then build
deal.II against that Kokkos installation with `DEAL_II_WITH_KOKKOS=ON`. Shared
linkage ensures deal.II and the application use one Kokkos runtime. This single
deal.II build supports CPU Serial and NVIDIA CUDA execution. For CUDA, set
Kokkos's GPU architecture to match the target device. Use the normal host C++
compiler for deal.II and the application; their CMake build rules invoke
Kokkos's CUDA launcher with the discovered toolkit path. The checked
configuration for this repository uses Kokkos 5.3.1, CUDA 13.3, and Ada
(`ADA89`).

For example, with an installed CUDA toolkit and a compatible Kokkos checkout:

```sh
CUDA_ROOT=/path/to/cuda cmake -S /path/to/kokkos -B build/kokkos \
  -DCMAKE_CXX_COMPILER=/path/to/kokkos/bin/nvcc_wrapper \
  -DCMAKE_INSTALL_PREFIX="$PWD/build/kokkos-install" \
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DBUILD_SHARED_LIBS=ON \
  -DKokkos_ENABLE_SERIAL=ON -DKokkos_ENABLE_CUDA=ON \
  -DKokkos_ARCH_ADA89=ON -DCUDAToolkit_ROOT=/path/to/cuda
python3 tools/cmake_build.py build/kokkos --parallel 1
cmake --install build/kokkos

cmake -S deal.ii -B build/dealii \
  -DCMAKE_CXX_COMPILER=/usr/bin/g++ \
  -DCMAKE_INSTALL_PREFIX="$PWD/build/dealii-install" \
  -DKokkos_DIR="$PWD/build/kokkos-install/lib/cmake/Kokkos" \
  -DDEAL_II_WITH_KOKKOS=ON -DCUDAToolkit_ROOT=/path/to/cuda
python3 tools/cmake_build.py build/dealii --parallel 1
cmake --install build/dealii
```

The application and test CMake projects share a CUDA discovery module that
finds the toolkit before deal.II probes the Kokkos compiler, using `CUDAToolkit_ROOT`,
`CUDA_ROOT`, `nvcc` on `PATH`, and common local toolkit locations. It stores
the resolved path in the build cache and embeds it in generated compile and
link commands, including both `CUDA_ROOT` and the toolkit's `bin` directory on
`PATH` through one shared CMake helper used by both projects. The `PATH`
injection is de-duplicated, so reconfiguring a build tree does not keep
accumulating toolkit entries. This makes ordinary
`cmake --build` invocations work from clean shells even when shell startup
files were not loaded. This also avoids the app and test build configurations
drifting apart. Use `tools/cmake_build.py` for standalone
CUDA-enabled Kokkos and deal.II build trees; it recovers `CUDA_ROOT` from the
configured toolkit path, resolves `nvcc` symlinks to the real toolkit root,
and supplies both it and the toolkit `bin` directory during the build. For a
standalone Kokkos build, it also saves that environment in the compile and
link launchers and regenerates the rules. After the first helper build, plain
`cmake --build` commands on that tree keep working from clean shells. Use the
helper for the initial Kokkos build and whenever the tree is reconfigured. On
this workstation, CUDA 13.3 is installed at
`~/.local/cuda-13.3`.
The helper also recognizes CMake's untyped `-DKokkos_ENABLE_CUDA=ON` cache
entry; if that CUDA build has lost its toolkit path, it stops before building
with an install-or-set-`CUDA_ROOT` message instead of failing later inside
`nvcc_wrapper` with `nvcc: command not found`.

For CUDA builds, the application and test projects also remove CMake's default
optimization switches from the compiler flags. deal.II supplies the effective
optimization level to `nvcc_wrapper`; omitting CMake's redundant `-O3` avoids
the recurring warning about competing optimization levels without changing
the resulting `-O2` build. CUDA 13.3 also emits a locationless diagnostic
`#20014-D` while compiling deal.II/Kokkos template code, so the shared CUDA
configuration suppresses that one diagnostic only; other nvcc warnings remain
visible.

The `tests` CMake project builds tests against the selected deal.II and Kokkos
installations. Configure and run both backends with:

```sh
cmake -S . -B build/app \
  -Ddeal.II_DIR=/path/to/dealii/lib/cmake/deal.II \
  -DKokkos_DIR=/path/to/kokkos/lib/cmake/Kokkos
python3 tools/cmake_build.py build/app --parallel 1
ctest --test-dir build/app --output-on-failure
```

The root build includes end-to-end Serial and CUDA runs of the 2D and 3D smoke
cases when CUDA is enabled in Kokkos. It also registers the bounded-memory
optimization option matrix: the current suite has 24 small cases, all 24 run
on Serial, 22 run on CUDA, and all 22 shared histories pass parity. Two native
deal.II MatrixFree cases are CPU-only. These are integration smokes, not
academic reference benchmarks. Keep build parallelism at one job
on memory-constrained machines. Run a case manually with:

CUDA builds using Makefiles register `cuda_build_environment_rules`, which
checks that generated compile commands restore the cached toolkit path in
clean shells and that `nvcc_wrapper` receives only one optimization level.
This is a small configuration regression check; CUDA app compilation should
still use one build job to stay within the machine's memory limit.

```sh
python3 tools/topd2.py run cases/minimal.json \
  --executable build/app/topd2 --backend serial --output-dir build/results
```

Inspect the resolved case and selected optimizer limits before a run. The
explain report lists gradient/Hessian requirements, supported formulation,
continuous or binary design representation, and supported inequality types:

```sh
python3 tools/topd2.py validate cases/mma-heat-2d.json --explain
```

OC currently accepts NAND continuous-density cases with one volume
inequality. ESO is available as a bounded 2D NAND elasticity cantilever
execution path; its current smoke run reaches target volume but has higher
compliance than the initial solid and does not qualify design quality. BESO is
an experimental prototype for single-load 2D elasticity
cantilevers. It requires binary identity or one-field sensitivity mapping,
linear SIMP (p=1) or RAMP (q=0), no regularization, zero density lower bound,
and a uniform mesh. Fixed-rate BESO can be reproduced by leaving
`beso_rate_decay_iterations` and `beso_stability_window` at zero. Set a positive
`beso_rate_decay_iterations` (at least two) and a
`beso_final_evolutionary_rate` no greater than `min(move_limit, 0.02)` to linearly
decay its per-update flip rate. Set `beso_stability_window` to stop after that
many unchanged updates at the exact rounded target volume. The 128×64 rate-decay
screen reduced perimeter and improved compliance relative to the prior matched
connected-BESO screen, but still changed at update 300 and is not topology
qualified; see [the report](benchmarks/beso-rate-decay-screen.md). The 16×8
stability case is only a stop-control check. CPU and CUDA unit checks cover
deterministic ranking, discrete volume, stable updates, and nonuniform-cell
rejection. This is unqualified implementation evidence, not a research result. The 2D cantilever path also accepts independent `beso_volume_evolution_rate`, `beso_swap_budget_ratio`, and `beso_maximum_addition_ratio` settings. A matched 64×32 diagnostic found lower compliance but higher perimeter and oscillation with volume evolution; the 0.5% addition cap reduced late response fluctuations but did not make the field visually acceptable or converged. See [the BESO volume-evolution report](benchmarks/beso-volume-evolution.md); BESO remains experimental and unqualified. `BESO_CONNECTED` also rejects 2×2 checkerboard edits that would create a point-contact boundary. A 128×64 well-composed result exports a watertight STL, but equal-volume solid reanalysis is still 10.8% worse than thresholded OC/MMA and its p90 member-width proxy is thicker. See [the manifold and solid qualification](benchmarks/beso-connected-manifold-and-solid-qualification.md); this is a quality failure, not a pass. A matched 128×64 fixed-volume screen found that a 0.2% swap budget lowers equal-volume solid compliance from 2.67064 to 2.41883 and p90 width proxy from 19 to 15 cells, at the cost of slightly higher perimeter. A 500-update run and a four-update tabu trial still fail to converge; see [the swap-budget and cycle screen](benchmarks/beso-budget-cycle-screen.md). Keep BESO experimental. A matched filter-radius sweep shows thinner webs at smaller radii but worse realized compliance and perimeter; see [the filter-radius report](benchmarks/beso-filter-radius-screen.md). The unchanged-design stop also waits for active tabu entries to expire, preventing tabu-blocked moves from being reported as convergence. Connected BESO now restores its best exact-volume design visited when a cycling run ends at a worse state; `optimization.json` records the selected update. In a 300-update case, the selected update 192 improved equal-volume solid compliance to 2.40742 but left the p90 width unchanged at 15 cells, and the run still hit its cap. See [the best-visited cycle report](benchmarks/beso-best-visited-cycle.md). Exact-state cycle detection now stops the four-update BESO cycle at update 183 of a 500-update budget on both CPU and CUDA, preserving the same selected update and binary field; see [the cycle-detection report](benchmarks/beso-cycle-detection.md). An experimental `BESO_CONNECTED` maximum-width ranking term can be selected with `beso_maximum_member_width_cells` and `beso_maximum_member_width_penalty`; leave both at zero to disable it. It penalizes high local solid fractions but is not a strict member-width constraint. In the matched 128×64 screen, weight 0.0004 reduced p90 width from 15 to 13 cells at 4% higher realized solid compliance and 19% higher perimeter; weight 0.001 reduced width further but caused a large stiffness loss. The 0.0004 candidate is not converged or qualified, so keep the control off unless investigating this tradeoff; see [the maximum-width screen](benchmarks/beso-maximum-width-screen.md). The BESO topology-quality gate remains failed.

MMA accepts the volume bound
plus one differentiable mean-temperature upper bound for thermal-compliance heat
cases in 2D and 3D, currently for one load case. A dense Serial-only SAND_SQP
adapter is available for bounded 2D Q1 heat and plane-strain elasticity cases.
Heat SAND has an independent NAND match; elasticity SAND now has a fixed-density
deal.II/NAND response check on the 8×4 case. Jacobian checks, broader starts,
and scale qualification remain open. GCMMA has narrow NAND cases for 2D heat
and elasticity; ESO is a separate binary update. Trust-region and interior-point
methods remain planned and are not aliases for existing updates.
`Optimizers/optimizer_capabilities.json` is the canonical capability source;
regenerate the C++ table after editing it with
`python3 tools/generate_optimizer_capabilities.py`. CTest checks that the
checked-in generated table has no drift.

Rerun only the 2D/3D density-to-solid extraction from a saved density VTU with
the realization settings and boundary tags in a case file. This does not rerun
optimization or solid reanalysis; use `run` for the full workflow.

```sh
python3 tools/topd2.py realize cases/mvp-cantilever-solid.json \
  --density-field build/results/mvp-cantilever-solid.vtu \
  --output-dir build/replayed-realization \
  --source-run-id mvp-cpu-verified-001
```

For 3D cases the command writes the STL, binary mask, and realization record;
2D cases also write the planar profile. The source run ID is recorded in the
provenance record and defaults to the case name.

Run the heat volume-to-sink example through the same command path with:

```sh
python3 tools/topd2.py run cases/minimal-heat.json \
  --executable build/app/topd2 --backend cuda --output-dir build/heat-results
```

Run the matrix-free heat case on either backend with:

```sh
python3 tools/topd2.py run cases/minimal-heat-matrix-free.json \
  --executable build/app/topd2 --backend serial --output-dir build/heat-mf-serial
python3 tools/topd2.py run cases/minimal-heat-matrix-free.json \
  --executable build/app/topd2 --backend cuda --output-dir build/heat-mf-cuda
```

This writes the resolved input JSON, iteration history CSV, and final density
VTU under `build/results/`. The runner supports 2D elasticity cantilevers and
heat cases, plus 3D elastic cantilever and heat volume-to-sink optimization
through the NAND workflow. OC accepts the single volume bound; MMA also
accepts one named-region mean-temperature upper bound for heat alongside
volume.
Generated 3D cantilever and volume-to-sink heat cases accept a physical
`mesh.origin` triplet and positive `width`, `height` and `depth`. Use
`python3 tools/topd2.py validate CASE.json --explain` to inspect bounds,
cell spacing and load or sink locations in `model.physical_geometry`.
The [translated box checks](benchmarks/generated-box-geometry.md) include
density, VTU, STL and solid checks on both backends.
Both dimensions run the filter, sensitivity transpose, and optimizer update with
Kokkos Serial or CUDA, while finite-element assembly and solves
run on the CPU. The 3D state models support assembled direct and CG solves.
Heat and elasticity cantilever optimization support matrix-free CG-Jacobi in
2D and 3D. Four `mma-*.json` cases exercise MMA on both physics and dimensions.
The cases `minimal-elasticity-matrix-free.json`,
`minimal-elasticity-3d-matrix-free.json`, `minimal-heat-matrix-free.json`, and
`minimal-heat-3d-matrix-free.json` exercise these paths.

The 3D elasticity cantilever applies its end-face traction over a patch.
`load.patch` sets normalized `center_y`, `center_z`, `width_y`, and `width_z`.
The solver integrates the overlap of each boundary face with the patch.
The 16×16×32 reference case uses a 20%
by 20% centered patch.

Run the 3D heat optimization case on either backend with:

```sh
python3 tools/topd2.py run cases/minimal-heat-3d.json \
  --executable build/app/topd2 --backend serial --output-dir build/heat-3d-serial
python3 tools/topd2.py run cases/minimal-heat-3d.json \
  --executable build/app/topd2 --backend cuda --output-dir build/heat-3d-cuda
python3 tools/topd2.py run cases/minimal-heat-3d-matrix-free.json \
  --executable build/app/topd2 --backend serial --output-dir build/heat-3d-mf-serial
python3 tools/topd2.py run cases/minimal-heat-3d-matrix-free.json \
  --executable build/app/topd2 --backend cuda --output-dir build/heat-3d-mf-cuda
python3 tools/topd2.py run cases/minimal-elasticity-3d.json \
  --executable build/app/topd2 --backend serial --output-dir build/elasticity-3d-serial
python3 tools/topd2.py run cases/minimal-elasticity-3d.json \
  --executable build/app/topd2 --backend cuda --output-dir build/elasticity-3d-cuda
```

For just the component tests, the `tests` project builds against the selected
deal.II and Kokkos installations. Configure and run them with:

```sh
cmake -S tests -B build/backend-smoke \
  -Ddeal.II_DIR=/path/to/dealii/lib/cmake/deal.II \
  -DKokkos_DIR=/path/to/kokkos/lib/cmake/Kokkos
python3 tools/cmake_build.py build/backend-smoke --parallel 1
ctest --test-dir build/backend-smoke --output-on-failure
```

If Kokkos was built with CUDA enabled, CMake also registers CUDA tests. Ensure
the CUDA toolkit libraries are available through the runtime linker path and
the NVIDIA driver is installed. The CPU tests can still be run independently:

```sh
ctest --test-dir build/backend-smoke --output-on-failure -R 'serial|elasticity'
```

Backend tests cover Kokkos execution, SIMP material interpolation, and 2D/3D
density filtering on Serial and CUDA. The 3D elasticity and heat tests check
direct/CG state parity and run small optimization cases on both backends. Root
case tests verify 3D density outputs and compare the end-to-end histories across
backends. Heat solver tests compare assembled direct, assembled iterative, and
matrix-free iterative results in both dimensions.

The heat model provides a scalar Q1 steady solve on the unit square and unit
cube with a constant or cellwise conductivity, a volumetric source, and
per-edge or per-face fixed-temperature, prescribed-flux, or insulated
conditions. The heat NAND
case uses SIMP conductivity and minimizes source-weighted mean temperature
(thermal compliance) under a material volume bound. The model also exposes
named rectangular-region mean-temperature responses in 2D and 3D with adjoint
design gradients. Both dimensions can select mean temperature as the
optimization objective from a case file; `cases/heat-mean-temperature-3d.json`
demonstrates the 3D matrix-free MMA path. The 3D response's directional
finite-difference check, assembled/matrix-free parity, and end-to-end Serial/
CUDA case tests pass. The 2D response's finite-difference check also runs on
both backends. Fixed-density compliance evaluators are available in 2D and 3D,
and all four dimension/response combinations accept the configurable minimum
conductivity ratio. CPU/CUDA directional finite differences cover ratios 0.025,
0.2, and 0.8 for both SIMP and RAMP across the 2D responses and 3D mean
temperature and volume-to-sink compliance. RAMP checks include the `q=0`
linear interpolation limit and `q=2.4`. End-to-end 2D and 3D RAMP cases at
`q=0` and ratio 0.8 match across CPU/CUDA to 2.3e-16 in objective history
and 1.2e-16 in volume history. The
manufactured-solution test checks second-order L2 convergence for an
all-Dirichlet case and a mixed case using flux and insulated edges. It checks
source and prescribed-flux integrals and tracks the computed boundary-flux
balance as the mesh is refined. The solver accepts rectangular meshes with
arbitrary positive subdivision counts. Run the heat tests with
`ctest --test-dir build/backend-smoke --output-on-failure -R heat_manufactured`.
The finite-element solve currently runs on the CPU; Kokkos Serial and CUDA run
the filter, sensitivity transpose, and OC design update. Matrix-free CG applies
the heat operator from cell quadrature data without assembling a global sparse
matrix. A parity test compares its state and adjoint solutions with assembled
direct solves, and end-to-end Serial/CUDA cases compare their optimization
histories. Selecting the named mean-temperature response as a case objective is supported through
`response.type` and `response.region` in the case file. Using it as a separate
constraint alongside another objective remains planned work.

Half-MBB accepts physical rectangle bounds. Its horizontal restraint,
point force and roller move with the rectangle. The full MBB adaptation
keeps its original 3 × 1 bounds. Both use plane stress. The centered-sink
heat case accepts translated and scaled squares. See the
[generated geometry checks](benchmarks/beam-sink-geometry.md).

The elasticity model also has a fixed-design half-MBB verification solve. It
checks reaction balance and the free-DOF residual. `mbb-smoke` is the coarse
CLI case. `mbb-reference` uses the DTU top88 density-filter setup: 60×20
elements, volume fraction 0.5, SIMP penalty 3, zero design lower bound,
stiffness floor `1e-9`, and a filter radius of 1.5 elements. The input allows
up to 500 iterations and stops at a maximum design change of 0.01. TO_D2 vertically reflects the reference
load and roller locations, which preserves the half-beam problem.

The archived independent reference result is compliance 218.8032, volume
fraction 0.499981, and 127 iterations. TO_D2 converges in 126 iterations with
compliance 218.8005 and volume fraction 0.5. The comparison checks compliance
within 1%, volume within `3e-5`, and iteration count within one iteration. A second
gate refines to 120×40 while keeping the physical filter radius at 0.075 (3 cell
widths). Top88 reports compliance 219.258260 in 391 iterations; TO_D2 reports
219.260565 in 386 iterations (volume fractions 0.500004 and 0.500000). The refined
case takes 28.03 s at 95,412,224 B peak RSS. Its independent reference and
reproducible run artifacts are archived under
`docs/assets/data/mbb-reference-120x40/`; the case and gate definition are
`cases/mbb-reference-120x40.json` and
`benchmarks/mbb-half-reference-120x40.json`. CTest runs the 120×40 outputs and
comparison gate as `mbb_reference_120x40_*`. Regenerate its independent reference
with `python3 benchmarks/top88_reference.py --nx 120 --ny 40 --filter-radius 3.0`.

A matched optimized Q1/Q2 pair now uses the same 60×20 design grid, reaching the
0.01 change stop in both orders. Q2 compliance is 3.57% higher. See the
[independent Q2 comparison](benchmarks/mbb-optimized-q1-q2-60x20.md),
[Q1 design with solid reanalysis](benchmarks/mbb-threshold-solid-60x20.md) and
[roadmap task 2.D.3](docs/plan.html#task-2-d-3).
Elementwise topology agreement is not yet a regression gate. Re-run the full
case with
`ctest --test-dir build/app --output-on-failure -R mbb_reference`.
To regenerate the independent sparse reference, install
`benchmarks/reference-requirements.txt` and run
`python3 benchmarks/top88_reference.py`. Its automated numeric check is
`python3 tests/test_top88_reference.py`. The reference specification follows
the [DTU 88-line code](https://www.topopt.mek.dtu.dk/apps-and-software/efficient-topology-optimization-in-matlab).
The heat literature comparison and the later 99-line comparison remain
planned work.
