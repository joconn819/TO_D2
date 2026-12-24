# TO_D2 research and verification report

## Scope

TO_D2 evaluates density based topology optimization for linear elasticity and
steady heat conduction in 2D and 3D. The release target includes a reproducible
density-to-solid workflow, CPU and CUDA design kernels, and fixed implicit
domains. The [benchmark crosswalk](academic-benchmark-coverage.md) distinguishes
published reproductions, adaptations and internal fixtures. A runnable example
alone does not qualify a published benchmark.

## Method

The finite element state solves use deal.II. Kokkos executes portable design
mapping and optimizer kernels on the configured backend. NAND solves the
state for each design and uses adjoints for reduced gradients. For symmetric
fixed-load compliance the state is the adjoint. SAND treats state and design
as variables and enforces the residual as an equality; a small PDE residual
alone does not certify stationarity. The app validates component combinations
before assembly. The case runner resolves inputs and records histories,
solver traces and timings. Realization thresholds the physical density,
preserves attachments and checks the resulting solid by reanalysis.

See the [option matrix](option-compatibility-matrix.md), [registered optimizer table](optimizer-capabilities.md), the
[method screen](method-mesh-screen.md), and the
[release evidence inventory](release-evidence.md) for actual supported paths.
Different adapters have different restrictions. Portable Q1 heat and elasticity
operators now run on Serial and CUDA for supported cases. Other paths retain
CPU solves. The [scale report](production-portable-elasticity-scale.md)
records the measured limits and the [switch screen](production-portable-switches.md)
records tested combinations.

## Selected evidence

| Experiment | Observation | Limit |
|---|---|---|
| [L-bracket stress](l-bracket-optimized-refinement.md) | 2D 80² and 160² compliance 421.25 and 419.19; normalized stress responses near 32.7187 | Fixed update budgets; aggregate excludes singular regions and does not bound the peak |
| [L-bracket 3D stress](l-bracket-stress-reference.md) | Independent Q1 stress derivatives and sharp-solid equilibrium checks pass | Sampled peaks vary with mesh and threshold |
| [Implicit heat](implicit-heat-method-comparison.md) | Matched NAND/SAND screens include independent conformal reanalysis | Substantial cut/conformal gaps and SAND stationarity errors remain |
| [Implicit elasticity](implicit-elasticity-nested-nand.md) | Filtered cut-cell pilot reduces compliance 438.19 to 143.41; gradient and design backend checks pass | 30 updates, CPU PDE solve |
| [Interface evolution](elasticity-interface-evolution.md) | Three area controlled plate steps have independent body fitted checks | Bounded pilot, approximate shape derivative |
| [Matched methods](method-mesh-screen.md) | Heat and elasticity screens preserve matched inputs; both longer SAND runs fail line search | No converged method ranking |
| [Portable elasticity](production-portable-elasticity-scale.md) | 64×32×32 passes paired 20-update checks; 512×256 pilots agree | The Serial 2D pilot exceeds the full-run time gate |
| [Portable heat](production-portable-heat-scale.md) | 512×256 and 40³ pass paired 20-update checks | Fixed budgets do not establish convergence |
| [Scale inventory](scale-coverage-inventory.md) | Records measured large CPU paths and solver traces | Fixed-budget runs are not converged designs |

The [active displacement study](displacement-constraint-cantilever-2d.md)
reaches the response bound on two meshes. Its thresholded solids show
the cost of preserving attachments and the response point. The valid
masks exceed the volume target. The [L-bracket threshold study](l-bracket-threshold-limits.md)
similarly identifies volume and stress failures. The [Q2 solid ladder](mbb-q2-matrix-free-solid.md)
and [3D heat study](burger-dirker-meyer-heat.md) provide further
refinement evidence with stated convergence limits.

## Verification and performance

Check geometry and boundary tags before comparing responses. Verify state
residuals and conservation separately from directional derivative checks,
then examine volume, stopping reasons and stationarity. Independent
reanalysis of a frozen physical field isolates analysis differences;
reoptimization on a new mesh is a separate experiment. For a thresholded
solid, record volume, connectivity, geometry checks, equilibrium and
performance loss. Resource reports distinguish wall time from peak host RSS.

The [release slice](release-evidence.md) describes a clean checkout procedure
and a hash inventory. Run with one thread and a 4 GiB process cap for the
recorded reproduction. The native build requires compatible deal.II and
Kokkos installations; CUDA additionally requires a matching toolkit and
runtime. Historical archives do not all identify the exact source revision.

## Limitations and next work

The [frozen input index](suite-manifest.json) validates all 16 case schemas and hashes. The 16-case crosswalk is an inventory of runnable inputs and gaps, not a
claim of 16 published reproductions. Several source conventions differ and
some runs hit their budgets. Stress aggregates are sampled and may exclude
singular locations. Fixed cut-domain and interface pilots use limited
geometry and boundary conventions; exact discrete shape derivatives,
general contour evolution remain open. The [implicit elasticity SAND pilot](implicit-elasticity-method-comparison.md) is bounded and nonstationary.
The production filtered elasticity SAND path retains the diagnostic stop
conditions in PLAN.md. Full optimizer and mesh qualification requires
converged runs, independent references and matched physical filter scales.
