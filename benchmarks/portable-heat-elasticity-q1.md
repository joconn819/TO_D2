# Portable conformal Q1 prototype

The two standalone targets `portable_heat_q1` and
`portable_elasticity_q1` use deal.II's portable matrix-free operator on
Kokkos's default execution space. They solve unit boxes in 2D and 3D with
homogeneous values on the left face and a uniform unit source or downward
body force. Elasticity uses isotropic unit Young modulus and Poisson ratio
0.3 (plane strain in 2D). Both use Q1, two Gauss points per direction,
cellwise SIMP with a 0.001 material floor and exponent 3, and five OC updates
at volume 0.4. These are deliberately small identity mapping fixtures.

The state is its own compliance adjoint for these symmetric operators and
fixed loads. Material interpolation, cell energy, derivative and OC volume
search and update execute in Kokkos. The state solve uses CG with identity
preconditioning. Setup, RHS construction, optional VTU output and independent
assembled UMFPACK reference checks run on the host. Reference checks cover
the initial and final objective and every cell derivative. Each solve
recomputes its residual. The program gates objective and gradient relative
gaps at 1e-8, residual at 1e-10, and volume at 0.4000000001. Timing separates
setup, all state solves and reference checks; total time includes the other
work. The host reference transfers the design and gradient twice. Optional
output transfers the final state, design and gradient.

## Build and reproduce

Configure separate Serial and CUDA trees against matching deal.II and Kokkos
installations. Build one target at a time under the repository's 4 GiB cap:

```sh
ulimit -v 4194304
python3 tools/cmake_build.py SERIAL --target portable_heat_q1 portable_elasticity_q1 --parallel 1
python3 tools/cmake_build.py CUDA --target portable_heat_q1 portable_elasticity_q1 --parallel 1
```

The pinned deal.II 9.9 pre-release header and Kokkos 5.3.1 exhibit a CUDA
failure when `DeviceBlockVector` initializes its Kokkos array with
`blocks{src}`. The minimal example in
`benchmarks/kokkos_array_init_reproducer.cc` reproduces the fault with
`REPRODUCE` defined; its default constructor uses the working assignment.
Apply the narrow workaround to the deal.II source header before building
the dependency, or to the installed header when using the existing build:

```sh
python3 tools/patch_dealii_kokkos_array.py DEAL_II/include/deal.II/matrix_free/portable_matrix_free.h
```

The tool rejects unrecognized headers and is idempotent. Reapply after
reinstalling deal.II. The tested installed header was patched; the linked
deal.II library was built from the pinned source before this header change.
The patch affects the inline constructor instantiated by these targets.

Run each executable with an optional output directory to write one VTU per
dimension, and capture stdout. Set the CUDA runtime library path for the
local installation. On systems with the local hwloc/X11 startup issue,
unset DISPLAY and XAUTHORITY and set `HWLOC_COMPONENTS=-gl`. CUDA runtime
runs must allow the driver's virtual address reservations; the compilation
address-space cap is not suitable for CUDA execution. Compare the four logs
with `tools/check_portable_q1.py` using its four named input arguments.

## Measured results, December 16

[Raw logs, VTU fields, resource records and parity audit](../docs/assets/data/portable-q1-20261216/)
record four successful executions on Serial and CUDA. Both physics pass
in 2D and 3D. Across the four executions and both dimensions, the
largest assembled objective gap is 1.10e-13, cell gradient gap 2.70e-12,
and recomputed residual 1.09e-12. Objective histories match at the 12
significant digits printed. All four CTests pass. VTU files contain the
state, density and compliance gradient for 192 2D or 288 3D cells.

Whole-process wall times were 1.06/1.09 s for heat and 2.92/1.90 s for
elasticity (Serial/CUDA). Peak host RSS was at most 311 MiB; sampled CUDA
process memory was 108 MiB. These short runs include output, host reference
assembly, startup and sampling overhead; they are not speedup benchmarks.

## Scope

The fixed box fixtures exercise only identity mapping and SIMP. The
application's other filters, projections, regularizers, constraints and
optimizers are outside this prototype. No large tier or MPI scaling claim
follows from these runs. Identity preconditioning is a limitation for
larger meshes.

The measurement host has an NVIDIA GeForce RTX 4060 Laptop GPU with
8,188 MiB reported VRAM. The bounded prototype runs use one host thread,
a 120 s limit per executable, a 4 GiB host RSS limit and a 6 GiB sampled
device memory limit. Device memory is sampled through `nvidia-smi` and
short peaks may be missed. The runner records executable hashes, timings,
observed memory and exit status.

## Scale protocol

The next prototype uses a device assembled Jacobi diagonal for the current
material and checks the same small assembled references with `--jacobi`.
The scale mode selects 512×256 in 2D, 40³ for 3D heat, and 64×32×32
for 3D elasticity. It skips assembled references at scale and records
recomputed residuals and volume. It retains the identity design mapping,
SIMP and OC; other switches require separate integration.

On the RTX 4060 Laptop GPU (8,188 MiB), the declared per-run limits are
6 GiB sampled device memory, 4 GiB host RSS and one host thread. First run
one update with a 600 s cap. Only if it passes and the projected cost fits,
run 20 updates with a 3,600 s cap. Stop on any failed numerical gate,
memory budget or timeout. Sampling can miss brief GPU memory peaks.

## Filtered design and residual repair

The optional `--filter-radius 0.2` uses the existing on-the-fly radial
filter for a two-field density mapping. The device applies its transpose
to compliance gradients and volume weights; OC enforces physical volume
through the weighted raw design. [Filtered evidence](../docs/assets/data/portable-filter-q1-20261216/)
covers both dimensions and physics with Jacobi on Serial and CUDA.
Centered differences of independent re-solves at two raw design
coordinates differ by at most 7.26e−9 relative. Histories agree at printed
precision and all residual and volume gates pass.

The first large 2D heat pilot [failed](../docs/assets/data/portable-scale-residual-failure-20261216/):
true residuals reached 3.49e−10 against the declared 1e−10 gate on both
backends. The revised solver restarts CG from its current state up to three
times after recomputing the true residual. The tolerance is unchanged.
The original run did not proceed to 20 updates.

Reproduce the filtered checks with `tools/run_portable_q1.py` using the
four executable arguments, a fresh output directory, `--jacobi` and
`--filter-radius 0.2`. The filter is a physical length on the unit box.
## Smooth projection

The optional `--projection-beta 4` applies the existing smooth Heaviside
map at threshold 0.5 after filtering. The device pulls compliance and
volume gradients through the projection and filter transpose. Projected
OC evaluates the actual physical volume for each multiplier trial.
Initialization also enforces the physical volume target.

[Beta 4 and 8 evidence](../docs/assets/data/portable-projection-q1-20261216/)
covers both physics, dimensions and backends. Centered differences check
the full compliance chain and volume derivative at two raw coordinates;
the largest relative discrepancy is 3.14e−9. Objective histories match
at printed precision and the volume, residual and assembled-reference
gates pass. These are fixed beta, five-update small-box runs.

Add `--projection-beta 4` to the filtered runner command above to
reproduce the first set. The accepted beta range is 1 through 8.
## Density regularization

The optional `--regularization gradient|double-well|phase-field` adds
the existing density penalty and its physical gradient to the compliance
objective. The prototype fixes weight 0.01 and length scale 0.1. OC
uses the combined design gradient; the output field named compliance
gradient remains the physical compliance gradient.

[Regularization evidence](../docs/assets/data/portable-regularization-q1-20261216/)
covers all three penalties with beta 4 and radius 0.2, plus phase-field
with identity mapping. Both physics and dimensions pass on Serial and
CUDA. The maximum centered derivative discrepancy is 3.22e−9; total
objective histories match at printed precision. The host penalty value
is evaluated independently for the derivative check.

## Material interpolation

The portable path accepts SIMP and RAMP using the application's material
kernels. `--material-parameter` sets the initial exponent or RAMP
parameter. Set both `--material-final` and `--material-steps` for linear
continuation. The state and derivative use the current parameter.

[Material evidence](../docs/assets/data/portable-material-q1-20261216/)
covers linear SIMP p=1 and RAMP q=0, plus continuation from each to 3.
The four configurations combine filtering, beta 4 and phase-field
regularization. Both physics and dimensions pass on Serial and CUDA;
the maximum centered derivative discrepancy is 8.18e−9. Histories match
at printed precision.

## Robust projection

With `--projection-beta B --robust-offset E`, the state uses the eroded
field at threshold 0.5+E and the volume constraint uses the dilated field
at 0.5−E. The nominal field uses 0.5. For fixed loads and monotone material
interpolation, the eroded field gives the largest compliance of the three.
Regularization, when enabled, is evaluated on that field. VTU output
includes all three densities; state and compliance gradient correspond
to the eroded field.

[Robust evidence](../docs/assets/data/portable-robust-q1-20261216/)
covers beta/offset 4/0.05 and 8/0.2, the latter with RAMP continuation.
Both physics and dimensions pass on Serial and CUDA. The largest centered
derivative discrepancy is 4.11e−9. The field audit checks ordering and
dilated volume in all 16 VTU files. The production switch matrix remains open.

## Constrained MMA

`--optimizer mma` uses the existing constrained MMA implementation on raw
design variables. The volume inequality uses the transpose of the filter
and, for projected designs, the dilated projection derivative. A bounded
shift restores nonlinear volume if a candidate exceeds 0.4. The shift
respects the raw move bound of 0.1. MMA may leave volume slack.

[MMA evidence](../docs/assets/data/portable-mma-q1-20261216/) covers the
identity map and a filtered, robust, phase-field stack with RAMP continuation.
Both physics and dimensions pass Serial/CUDA comparisons; the largest
centered derivative gap is 5.66e−9. The eight robust VTU files have dilated
volume between 0.3954 and 0.3992. No candidate required volume correction
in these short fixtures, so they do not exercise the correction branch.

## Projection continuation

`--projection-beta 1 --projection-final 8 --projection-steps 5` changes beta
linearly over five updates. Each change restores the dilated volume by a
bounded shift of the raw design and restarts MMA asymptotes. The continuation
shift is separate from the optimizer move limit. Both OC and MMA passed
Serial/CUDA comparisons for both physics and dimensions with robust projection.
The largest centered derivative gap was 7.33e−9; all 16 exported fields
passed their volume and ordering checks. [Evidence](../docs/assets/data/portable-continuation-q1-20261216/)
identifies the run settings and executable hashes.

## Sensitivity filter and transfer accounting

The [sensitivity and profiling archive](../docs/assets/data/portable-sensitivity-profile-20261216/)
checks the sensitivity filter after verifying the raw PDE derivatives. Both
physics and dimensions pass Serial/CUDA reference and objective parity checks.
The sensitivity filter is a heuristic update filter, so the centered derivative
check applies to the unfiltered PDE response.

The explicit Kokkos deep-copy callbacks recorded zero host-to-device and
device-to-host field copies during the iterations in all four CUDA cases.
Setup, reference and output copies are reported separately in `transfers.json`.
Scalar fills are excluded. The callbacks do not cover runtime transfers or
all copies inside deal.II, and scalar reductions can synchronize the device.
The corrected solver uses a separate vector for residual corrections; the
small tests did not need a correction.

## MMA dual transfer removal

Revision `943da0f` passes the small Serial/CUDA heat and elasticity checks
in 2D and 3D with MMA, filtering, robust projection, SIMP continuation and
phase-field regularization. All exported robust fields pass the ordering
and volume checks. Printed total objective histories match on both
backends. The [profile archive](../docs/assets/data/portable-mma-dual-resident-20261216/)
records zero explicit host/device copies during iterations in all four
CUDA fixtures. The small MMA multipliers are passed by value to kernels;
setup, reference and output transfers remain. This counter measures
instrumented Kokkos deep copies, not implicit transfers or kernel launch
costs. The large pre-change 3D heat run recorded 2,695 iteration copies.
