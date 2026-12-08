# TO_D2 development plan

Build a research code for **topology optimization in linear elasticity and steady heat conduction in both two and three dimensions**. Dimension is a first-class case setting: users must be able to select 2D or 3D without changing source code, and supported physics, formulations, solvers, and mesh choices must declare their dimensional capabilities. Use deal.II for finite elements, mesh and degree-of-freedom management, constraints, and integration. Use Kokkos for portable computational kernels, starting on a CPU and adding a GPU path once the numerical baseline is established. A case file should let a researcher change the analysis formulation, optimizer, linear solver, inputs, dimension, or supported mesh representation without editing the physics code.

The repository already has `Models/`, `Optimizers/`, `Responses/`, and `Solvers/`, and pins deal.II as a submodule. Start from that revision and record it with experiment results. In this plan, **conformal** means a body-fitted mesh. **Implicit** means a background mesh whose physical domain and boundaries are defined by a level set. A separate choice determines whether the *design* uses filtered densities or an evolving level set.

## Target feature set

| Choice | First implementation | Full release target |
| --- | --- | --- |
| Physics | 2D small-strain isotropic elasticity, plane stress | 2D plane stress and plane strain, 3D elasticity, 2D and 3D steady conduction, multiple load or source cases |
| Formulation | NAND with a reduced gradient | NAND and SAND using the same residuals, responses, material law, and design mapping |
| Design | Cellwise densities, selectable SIMP penalization, two-field density filtering, one volume bound | Independently selectable/stackable 0–1 controls (SIMP, RAMP, smooth projection, robust projections, and optional grayness regularization); selectable one-, two-, and three-field mappings; passive regions, continuation, and a separate evolving level-set workflow |
| Optimizer | Optimality criteria (OC) for compliance with a single volume bound | OC baseline, a general inequality-constrained NAND optimizer such as MMA, and an equality-capable optimizer such as IPOPT for SAND and NAND comparisons |
| Linear algebra | Assembled CPU operator, direct reference solve, then preconditioned CG | Swappable direct and iterative solvers; iterative solves select assembled or matrix-free operator application, with preconditioners and explicit support for SPD state systems and the SAND optimizer's systems |
| Geometry | Generated conformal mesh | Generated and imported conformal meshes, analytic and sampled implicit geometry, and independently verified sharp-interface reanalysis |
| Execution | Reproducible CPU build with Kokkos design kernels | CPU baseline, device-resident conformal NAND path for both physics, and a documented capability matrix |
| Evidence | One elastic optimization and a reproducible reference | At least 16 runnable optimization cases, separate PDE and derivative checks, and a reproducible final report |

### Design-field and filtering contract

Treat the design-field formulation and the filter implementation as explicit case options, and record both in resolved settings and result metadata:

| Field formulation | Fields and mapping | Gradient path |
| --- | --- | --- |
| One-field sensitivity filtering | One cellwise physical-density field; filter the objective and constraint sensitivities | Apply the sensitivity-filter rule to each response gradient before the optimizer update |
| Two-field density filtering | Design density `x` maps through a density filter to physical density `rho = H x` | Differentiate through the filter with its transpose, `H^T` |
| Three-field projected density | Design density maps to filtered density `rho_tilde = H x`, then to projected physical density `rho = P(rho_tilde)` | Apply the projection derivative `P'`, then the filter transpose `H^T` |

The PDE response and volume constraint must each name their physical-density field. Store design, filtered, eroded, intermediate, and dilated fields separately when present. Check directional derivatives through the full mapping, including the volume constraint. The case schema and optimization loops support selectable one-field sensitivity filtering, two-field density filtering, and three-field projected density; two-field remains the default. Single projection uses one smooth-Heaviside field for PDE and volume. Robust projection uses eroded density for the PDE, dilated density for the volume constraint and its move-limited correction, and intermediate density for reported fields; objective and constraint gradients use their corresponding projection derivatives followed by `H^T`. Serial/CUDA tests cover the projection functions, continuation schedule, separate objective/volume filter-projection derivatives, and 2D/3D elasticity and heat optimization paths.

### Material interpolation and binary-design choices

Make interpolation and gray-scale control explicit case options, separate from the design-field/filter choice. A researcher must be able to select and configure each supported method in a case file, and combine compatible methods without changing the optimizer or physics implementation. Keep material interpolation, projection, robust manufacturing variants, and regularization as distinct controls because they act at different points in the design-to-physics mapping.

| Option | Purpose and required settings | Status |
| --- | --- | --- |
| SIMP | Penalize intermediate stiffness/conductivity with a selectable exponent and continuation schedule | Case-selectable start/end exponents with linear iteration-based continuation; defaults to fixed exponent 3 |
| RAMP | Alternative rational interpolation with a selectable parameter and iteration-based continuation | Case-selectable start/end parameters and linear continuation are implemented for 2D/3D elasticity and heat |
| Smooth Heaviside projection | Push filtered density toward 0/1 using selectable threshold and beta continuation; available only with three-field density mapping | Implemented for 2D/3D elasticity and heat with move-limited physical-volume enforcement and history output |
| Robust eroded/intermediate/dilated projections | Optimize a nominal design against projected variants to control minimum lengthscale and manufacturing bias | Case-selectable robust mode uses eroded objective, dilated volume constraint, and reported intermediate fields across 2D/3D elasticity and heat; Serial/CUDA model and derivative tests cover the field paths |
| Perimeter/gradient regularization | Penalize spatial variation or interface perimeter to discourage diffuse boundaries and control feature scale | Implemented as a selectable gradient penalty with weight and length scale; Serial/CUDA finite-difference checks cover 2D/3D |
| Double-well / phase-field regularization | Penalize intermediate densities directly with a selectable potential and length-scale parameter | Implemented as selectable double-well and combined phase-field penalties; connected to 2D/3D elasticity and heat optimizer paths |
| Other binary-promoting methods | Provide room for additional interpolation laws, projection functions, and grayness measures without changing the optimizer interface | Roadmap extension; add methods through explicit, validated case options |
| Continuation and regularization options | Selectable schedules for SIMP penalty, RAMP parameter, projection sharpness, and regularization strengths | Linear schedules implemented for SIMP, RAMP, and projection beta; regularization weight schedules and comparative benchmark sweeps remain planned |

Treat binary-promoting techniques as an explicit, selectable method family, independent from optimizer choice and filter/field count. Keep the controls distinct: material interpolation (SIMP, RAMP, and future laws) changes the physics coefficients; projection (including robust eroded/intermediate/dilated variants) changes the physical density; regularization (gradient or double-well/phase-field) adds a grayness or interface penalty to the objective. Implemented regularizers expose type, weight, and length scale and can be combined with projection; continuation schedules remain future work. Build this roadmap in order: (1) **complete** selectable SIMP exponent and linear continuation, (2) **complete** selectable RAMP parameter and linear continuation, (3) **complete** three-field smooth Heaviside projection, beta continuation, volume enforcement, and derivative checks, (4) **complete** robust eroded/intermediate/dilated projections with separate PDE and volume fields, (5) **complete** selectable gradient, double-well, and phase-field regularizers, (6) extend the schema and interfaces for future binary-promoting methods and regularization schedules, and (7) compare each method individually and in compatible combinations on matched elasticity and heat benchmarks in 2D/3D, reporting objective, constraints, volume, grayness, convergence, and realization quality. Keep hard thresholding in the separate realization stage: it converts a continuous result after optimization rather than encouraging binarity during optimization.

The run summary reports final grayness as the fraction of physical-density cells strictly between 0.1 and 0.9. History CSV files record objective, volume, change, active material law and parameter, and grayness at every iteration, including each continuation stage. Verify derivatives through interpolation, projection, filter, and volume. Compare methods at matched mesh, filter radius, target volume, and stopping tolerances; a hard threshold on the final field is a realization step and must not be presented as an optimization method.

### Dimensional support contract

Dimension is selected explicitly in every resolved case (`2` or `3`). Generated 2D meshes use rectangles; generated 3D meshes use boxes with an explicit depth and subdivision count. Imported and implicit geometry must likewise declare its dimension and provide dimension-compatible boundary and region tags. Models and components advertise supported dimensions, and configuration validation must reject unsupported combinations before a solve begins. Do not silently flatten 3D inputs or interpret a 3D mesh as a 2D problem.

The roadmap may introduce 3D after the 2D numerical baseline, but 3D is a required deliverable rather than an optional extension. The full release must support both elasticity and heat optimization in 2D and 3D. For each dimension, verify fixed-design state solves, sensitivities, optimization, and output fields. Run the portable optimization/design kernels on CPU and CUDA where available; tests must cover both backends and record any finite-element operations that still execute on the host.

Let `x` be the design variables, `rho(x)` the physical density after filtering and optional projection, and `y_i` a displacement or temperature field for load case `i`. Use the discrete free-DOF residual `R_i(y_i, x) = A_i(rho(x)) y_i - b_i(x)`, with prescribed field values incorporated consistently. Linear elasticity uses the symmetric gradient and an isotropic constitutive law. Heat conduction uses the temperature gradient and scalar conductivity. Use positive stiffness and conductivity floors for the density models. Keep design-dependent right-hand-side terms in the derivative contract so extensions can account for them.

- **NAND (nested analysis and design).** The optimizer proposes `x`. Solve each state equation, evaluate the responses and constraints, then obtain reduced gradients from adjoints and the transpose of the design mapping. For a response `J`, solve `R_y^T lambda = J_y^T` and evaluate `dJ/dx = J_x - lambda^T R_x`. For compliance with homogeneous essential data and a fixed load, reuse the state as the adjoint when the operator is symmetric.
- **SAND (simultaneous analysis and design).** The optimizer owns `(x, y_1, ..., y_n)` and enforces `R_i = 0` as equality constraints. Supply objective and constraint partial derivatives, residual Jacobian and transpose actions, and the sparse representation required by the first optimizer adapter. Establish variable and residual scaling, supported Hessian treatment, and feasible-state initialization. Terminate on physical residuals, design constraint violation, and stationarity using thresholds defined per experiment.
- **Compare the two on equivalent discrete problems.** Use shared meshes, loads, filters, initial design, and continuation stages. Evaluate both final designs with an independent state solve. Report objective, volume and other constraint errors, state residual, stationarity, time, and peak memory. Topology optimization is nonconvex, so retain feasible outcomes with different objectives and explain the comparison conditions.

### Proposed repository layout and boundaries

| Location | Owns |
| --- | --- |
| `Models/` | Elastic and thermal PDEs, material interpolation, state residuals, and derivative actions |
| `Responses/` | Objectives and constraints with state and design partial derivatives |
| `Solvers/` | Operator and preconditioner adapters, state and adjoint solves, solver diagnostics |
| `Optimizers/` | Optimizer adapters and capability checks for bounds, inequalities, and equalities |
| `Design/` | Design fields, filters, projections, passive masks, and level-set updates |
| `Meshes/` | Mesh generation and import, boundary and region tags, implicit geometry and quadrature |
| `App/` | Case schema, component construction, NAND and SAND drivers, CLI, and run output |
| `benchmarks/`, `tests/`, `report/` | Cases and reference manifests, numerical checks, and reproducible report sources |

Create directories as their first features land. Keep deal.II types in discretization and operator code, Kokkos views in kernel and data adapters, and third-party optimizer types in their adapters. Use a run configuration to select components. Require each component to declare the capabilities it needs and provides, including equality support, matrix symmetry, assembled matrix access, vector memory space, and mesh support. Validate the requested combination before assembling a system. A new response, optimizer, or solver should require an adapter and registration plus its numerical checks.

## Step-by-step roadmap

### 0. Establish the build and numerical conventions

1. Add a top-level CMake project that finds a configured deal.II installation built from the pinned submodule. Document how to configure that dependency and use one compatible Kokkos build across deal.II and TO_D2.
2. Set up a CPU development preset, initialize Kokkos in the application, and record build and dependency information. Add a minimal CLI and a single versioned case schema with a resolved configuration dump.
3. Establish double precision, units, elasticity plane assumptions, temperature reference conventions, boundary tag rules, and common run status codes. Record residual norms and how stopping tolerances are normalized.

**Exit gate:** A fresh checkout builds from the documented CPU recipe, and the CLI can read and validate a minimal case.

### 1. Deliver the MVP: 2D conformal elasticity in NAND

1. Generate a rectangular cantilever, clamp one edge, and apply a traction over a finite patch. Assemble a Q1 displacement operator with deal.II and verify the fixed-design solution against an elasticity patch test and a direct reference solve.
2. Add cellwise densities, SIMP Young's modulus, and a distance-weighted density filter. Compute the physical volume from the filtered density and apply the transpose of the filter in derivatives. Use Kokkos CPU kernels for material interpolation and elementwise design or sensitivity operations.
3. Implement compliance and a volume bound, the reduced gradient, an OC update with move limits, and a volume search. Verify objective and volume derivatives by directional finite differences at interior designs. Record convergence by objective and design change, volume violation, and state residual.
4. Export VTU fields and a CSV iteration history. Supply a small cantilever case with expected values, tolerances, and a one-command run recipe.

**Exit gate:** The checked-in case runs from configuration alone, produces a feasible final design with lower compliance than the feasible uniform initial design, and passes the state and gradient checks.

The MVP is deliberately 2D to keep the first verified result small. Before declaring the core framework dimension-complete, add the corresponding 3D cases and checks described in steps 3 and 7; the 2D MVP does not waive the 3D release requirement.

### 2. Add heat conduction and the first published comparison

1. Add a scalar Q1 steady heat equation with fixed temperatures, flux and insulated boundaries, and volumetric heat sources. Implement SIMP conductivity and thermal compliance for a fixed source with a zero reference temperature at the sink. Verify temperature convergence using a manufactured solution and check source-to-boundary heat balance.
2. Run a volume-to-sink optimization through the same NAND driver. Add mean temperature over a named region, with an adjoint check that exercises the general response path.
3. Port the published MBB beam setup as a separate reference case. Match the mesh, supports, loading, filtering, volume convention, and penalization of the chosen reference code before comparing values. Keep differences in discretization or stopping rules in the case manifest. Use the DTU [99-line reference](https://orbit.dtu.dk/en/publications/a-99-line-topology-optimization-code-written-in-matlab/) and [88-line density filter reference](https://orbit.dtu.dk/en/publications/efficient-topology-optimization-in-matlab-using-88-lines-of-code/).

   **MBB reference evidence:** `cases/mbb-reference.json` matches the DTU 88-line code's density-filter branch (`ft=2`) at 60×20, volume fraction 0.5, penalty 3, zero design lower bound, stiffness floor `1e-9`, and 1.5-element filter radius. `benchmarks/top88_reference.py` is an independently assembled sparse Python reference. The recorded reference compliance is 218.8032 (127 iterations); TO_D2 reports 218.8005 (126 iterations), with volume fractions 0.499981 and 0.5. The end-to-end check gates compliance within 1%, volume within `3e-5`, and iteration count within one. Elementwise topology agreement is not yet a regression gate. The case uses a 500-iteration safety cap and vertically reflected but mechanically equivalent load/support locations. The heat literature comparison and the later 99-line comparison remain outstanding.

**Exit gate:** Both physics run through the same NAND path, and documented elasticity and heat reference checks can be repeated from saved case files.

### 3. Make cases, responses, optimizers, and solvers interchangeable

1. Add a sparse direct reference adapter and CG with Jacobi and one stronger preconditioner such as geometric multigrid or AMG. Let iterative solves select assembled or matrix-free operator application while retaining the assembled direct solve as the reference. Reuse setup across load cases where valid and define when a design change invalidates it. Compare state and adjoint solutions and residuals between direct, assembled iterative, and matrix-free iterative paths.

   **Solver adapter progress:** `Solvers/LinearSolver.hpp` now provides a stateful sparse-direct adapter, CG with Jacobi, and CG with SSOR. It reports relative residuals and retains its factorization or preconditioner for repeated right-hand sides. Runtime solver selection from case files and full-PDE parity checks are implemented. Direct solves use assembled matrices; iterative matrix-free operation is available for heat and elasticity cantilevers in 2D/3D with CG-Jacobi. Broader preconditioner support remains outstanding.
2. Add selectable sensitivity, density, and projected-density field formulations; expose SIMP and RAMP material laws and their continuation controls; add smooth and robust eroded/intermediate/dilated projections; extend MMA to displacement and temperature constraints, weighted load cases, and passive solid and void regions. Specify whether each response sees raw, filtered, or projected variables and check derivatives through the complete chain.

   **Optimizer adapter progress:** `Optimizers/MovingAsymptotes.hpp` contains a Kokkos-portable separable MMA subproblem update for the single-volume path. The application currently passes only the volume inequality to either OC or MMA, so response constraints are not yet available from cases. Four MMA smoke cases cover the physics/dimension combinations, and Serial/CUDA histories agree. One-field sensitivity filtering, two-field density filtering, and three-field projected density are selectable in supported optimization paths. CPU/CUDA regression tests cover elasticity and heat in 2D and 3D; the default remains two-field density filtering. SIMP and RAMP parameter schedules and smooth projection beta continuation are validated case options. SIMP defaults to fixed exponent 3; active law, parameter, and gray fraction are recorded in history. Robust projections and gradient/double-well/phase-field regularizers are selectable and tested. Regularization continuation, weighted load cases, passive regions, and response constraints remain outstanding.
3. Add dimension-aware generated domains and Gmsh mesh import with named physical regions. Provide 2D rectangles and 3D boxes with explicit extents and subdivisions; extend both heat and elasticity models, design filters, sensitivities, optimization loops, and field output to each dimension. Accept scalar and vector constants, analytic expressions, and tabulated or sampled fields for eligible material, load, and initial-design inputs. Define interpolation, coordinate frames, units, and out-of-domain behavior. Add checkpoints with schema version, mesh identity, dimension, and design mapping so restart validates compatibility.
4. Accept scalar and vector constants, analytic expressions, and tabulated or sampled fields for eligible material, load, and initial-design inputs. Define interpolation, coordinate frames, units, and out-of-domain behavior.
5. Publish example configurations that swap one component at a time. Reject missing or overlapping tags where ambiguous, conflicting constraints, unsupported solver choices, dimension mismatches, or fields with the wrong dimension. Document command-line overrides and export the resolved inputs for provenance.

   **Dimensional progress:** Case validation and the CLI wrapper accept explicit 2D rectangles and 3D boxes. Both physics have end-to-end optimization cases in 2D and 3D, with OC and MMA available for the single-volume-bound NAND path. The 3D elasticity and heat cantilever/volume-to-sink models have SIMP sensitivities, Kokkos 3D density filtering, and VTU output. Matrix-free CG-Jacobi is available for heat and elasticity cantilevers in both dimensions. Assembled/matrix-free and OC/MMA cases are tested on Serial and CUDA with history parity and output checks. A named rectangular-region 3D mean-temperature response and its adjoint design sensitivity are implemented and selectable as the optimization objective in case files; Serial/CUDA tests verify assembled/matrix-free response parity, directional finite-difference gradients, and end-to-end outputs. Finite-element assembly and operator actions still run on the CPU. Arbitrary box extents, using mean temperature as a separate constraint alongside another objective, richer 3D boundary and benchmark inputs, and broader 3D case support remain outstanding.

**Exit gate:** A researcher can run multiple configurations of the same case by changing only the input file. Supported 2D and 3D cases run end to end through that interface, and equivalent solver choices agree within documented tolerances.

### 4. Implement and validate SAND

1. Wrap the shared physics and responses in a full-space nonlinear program. Add a feasible warm start from the uniform design and expose the block Jacobian for design and all state fields. Verify residual linearizations by finite differences and check transpose identities before connecting the optimizer.
2. Integrate an equality-capable optimizer on small assembled cases. Use a sparse direct solver available through the optimizer for its first linear systems and record the solver separately from the state solve. Track scaling and the cost of constraint and Jacobian evaluation. Add a limited-memory Hessian mode if supported and establish its convergence behavior on the small suite.
3. Connect the same optimizer to the reduced formulation for a comparison that controls for optimizer choice. Run matched elasticity and thermal problems at two mesh sizes and several initial densities. Check both results using the independent analysis path.

**Exit gate:** One case file per physics can switch between NAND and SAND through configuration. Both produce feasible results and repeatable convergence records. The report includes any method or scale at which convergence deteriorates.

### 5. Support implicit geometry and evolving interfaces

1. Add an implicit domain adapter for analytic signed distances and sampled scalar fields. Define boundary tags for cut surfaces, choose active cells and DOFs, and use deal.II's nonmatching integration for volume and surface terms. Keep the same case-level description of materials, sources, supports, and objectives.
2. Implement weak Dirichlet conditions with Nitsche's method and stabilize small cut cells, beginning with heat and extending to elasticity. Validate volume and boundary quadrature, manufactured solutions, heat and force balance, and sensitivity to moving an interface close to a cell vertex. Track conditioning against cut fraction and refine the preconditioner as needed. Use the [deal.II step-85 tutorial](https://dealii.org/9.7.0/doxygen/deal.II/step_85.html) as a starting point.
3. On the fixed implicit domain, run the density workflow using cut volumes and quadrature. Verify consistent derivatives through filters and volume integrals near the boundary. Use matching physical boundary patches and compare conformal and implicit responses under mesh refinement.
4. Add a sharp-interface workflow that initializes from an analytic field or a density contour, differentiates the implemented state and objective with respect to interface motion, and updates the level set in a volume-constrained NAND loop. Define the initialization and hole-seeding strategy, step control, reinitialization, and transfer after geometry updates. Check shape derivatives for smooth interface perturbations and quantify volume changes due to reinitialization. Start in 2D and reanalyze the resulting geometry with an independently generated conformal mesh.

**Exit gate:** Both physics have conformal and implicit optimization cases that hold the exterior geometry fixed. The 2D sharp-interface workflow also changes the material boundary during optimization and reports agreement with conformal reanalysis under refinement. Publish supported combinations, including which implicit modes expose derivatives to SAND.

### 6. Add matrix-free Kokkos execution and scaling measurements

1. Add a case-level operator representation choice for iterative solvers: assembled or matrix-free. Keep direct solvers on the assembled path and reject unsupported solver/operator combinations during configuration validation. Use the pinned deal.II portable matrix-free examples to prototype the conformal heat operator, then add elasticity, constrained operator application, diagonal or multigrid setup as applicable, and vector transfers. Compare matrix-free operator actions and adjoints with the assembled reference for random vectors and several density fields; compare iterative state and adjoint solutions and residuals against both assembled CG and the direct solve. See [deal.II step-64 and step-104 in the tutorial index](https://dealii.org/developer/doxygen/deal.II/Tutorial.html).

   **Matrix-free solver progress:** `MatrixFreeCGSolver` accepts any operator with a `vmult` action and a caller-owned reusable preconditioner. The 2D and 3D heat and elasticity cantilever operators recompute Q1 cell actions from FEValues and store no global sparse matrix; they use diagonal preconditioning and require homogeneous Dirichlet constraints. Case files select matrix-free CG-Jacobi, while direct and CG-SSOR combinations are rejected. Matrix-free optimization cases in both dimensions run on Serial and CUDA Kokkos backends with assembled-operator and backend history parity checks. These remain CPU finite-element actions and solves; device-resident operator actions remain outstanding.
2. Move repeated interpolation, response reductions, and sensitivities to Kokkos kernels. Run the full conformal NAND loop for both physics with the state and operator data resident on the device during repeated solves. Measure transfer time and distinguish CPU optimizer and filter work from device work. Record the accelerator, execution space, and dependency configuration.
3. Sweep mesh sizes and solver tolerances on CPU and GPU, then measure MPI scaling where the chosen deal.II/Kokkos backend supports it. Profile operator application, solve and preconditioner setup, filters, gradients, optimizer work, and I/O. Track degrees of freedom, iterations, and peak memory. Use the assembled path to establish numerical parity first. Evaluate cut-cell device execution and large SAND systems as separately measured extensions.

**Exit gate:** The CPU baseline and at least one supported GPU configuration run both conformal physics cases and agree within predeclared tolerances. Timing and memory claims include hardware, stopping criteria, and reproducible input files.

### 7. Complete the academic benchmark suite

Each entry gets a case file plus a manifest with provenance, dimensions, boundary and load definitions, objective and constraints, mesh and filter settings, initial design, run configurations, metrics, and expected tolerances. Record whether the case reproduces a published setup, adapts one, or uses a repository-defined reference. Keep small 2D cases for frequent optimizer-algorithm regressions, and use a refined 3D cantilever with at least a 16×16×32 cell grid (8,192 cells) to verify optimization results. The case `cases/elasticity-cantilever-16x16x32.json` exercises this resolution with matrix-free CG-Jacobi, and its Serial/CUDA histories are compared. That reference-resolution run uses the matrix-free iterative solver path to control memory; document separate routine, reference, and performance resolutions.

| Group | Planned runnable optimization cases |
| --- | --- |
| Elasticity, 2D (7) | End-loaded cantilever, half MBB beam, full MBB beam, L-bracket, bridge deck, two-load cantilever, displacement-constrained cantilever |
| Elasticity, 3D (2) | Prismatic cantilever and bridge slab |
| Heat conduction, 2D (5) | Square with narrow edge sink, two-sink square, square with localized hot spots, L-shaped conductor, mean-temperature constraint in a named region |
| Heat conduction, 3D (2) | Cube with a localized sink and cube with a cooled face |
| Mesh and formulation variants | Circular cutout in a loaded plate, curved thermal domain, evolving interface cases for both physics, matched NAND/SAND runs, and CPU/GPU repeats |

Use finite support and sink patches where the repository defines its own benchmark. Treat each literature setup as a reproduction only when its parameters and numerical conventions are matched. For thermal case definitions, start with [Gersborg-Hansen et al.](https://orbit.dtu.dk/en/publications/topology-optimization-of-heat-conduction-problems-using-the-finit/) and [the published 3D volume-to-surface problem](https://www.sciencedirect.com/science/article/pii/S0017931013006753). For 3D elasticity, start with [Ferrari and Sigmund's implementation](https://orbit.dtu.dk/en/publications/a-new-generation-99-line-matlab-code-for-compliance-topology-opti/).

**Exit gate:** All 16 base optimization cases have runnable inputs and checked reference output or documented tolerances. The variant suite establishes which formulation, geometry, solver, and backend combinations have been exercised. Separately catalog manufactured solutions, elasticity patch tests, gradient checks, and intentional failure cases.

### 8. Realize density fields as solid geometry

Treat topology extraction as a configurable postprocessing stage that preserves the optimized density field and its provenance. Compare at least these realization approaches in 2D and 3D:

1. Extract a boundary from a selected density isovalue using marching squares in 2D and marching cubes or marching tetrahedra in 3D. Record the threshold and report the resulting area or volume against the optimization target.
2. Regularize the extracted interface while controlling geometric deviation. Support smoothing, small-component and hole handling, and minimum-feature checks as explicit choices; do not silently delete or merge components.
3. Validate the output as closed, consistently oriented, manifold geometry with no self-intersections. Export a watertight surface mesh first, then add conversion to a single CAD solid body through a documented geometry-kernel adapter. Report conversion failures and preserve a mesh-based fallback.
4. Remesh the realized solid conformally and reanalyze elasticity or heat performance. Compare objective, constraints, and volume before and after realization so the report shows the cost of thresholding, smoothing, and CAD conversion.
5. Save the source density, isovalue, cleanup settings, extracted surface, solid export, validation report, and reanalysis case together. Add regression geometries with known component counts, holes, and volumes.

**Exit gate:** Each supported 2D/3D physics has at least one reproducible density-to-solid path. The exported surface is validated, CAD solid conversion is attempted through a declared adapter where available, and reanalysis quantifies the change from the optimized density result.

### 9. Run the experiments and write the final report

1. Freeze the case definitions, code and dependency revisions, tolerances, and hardware details. Save resolved settings, commands, run identifiers, and raw logs. Provide scripts that build plots and tables from those records.
2. Verify the PDE discretizations with refinement studies, the gradient chain with directional checks, and the cut geometry with conditioning and quadrature studies. Report coarse-to-fine changes in response values and the effect of mesh and filter scales on the designs.
3. Compare NAND with SAND using matched cases and feasible final states. Compare optimizers with the formulation held fixed, linear solvers with consistent residual targets, and conformal with implicit meshes at comparable physical resolution. Measure CPU and GPU wall time with warmup and repeated runs, and publish timing variability, work counts, and memory.
4. Write the report in `report/` with an abstract, problem definitions and literature, software architecture, discretization and derivatives, numerical verification, benchmark definitions, optimization results, performance, limitations, and a reproducibility appendix. Include field and topology plots, convergence histories, and comparison tables. Document nonconverged and unsupported runs along with successful results.
5. Package a tagged release with an install guide, a case schema and examples, a component extension guide, the capability matrix, scripts for running benchmarks and rebuilding plots, density realization and validation tools, and the report source and rendered report. Reproduce the MVP, one case per physics and formulation, an implicit case, a realized solid, and a report figure from a clean checkout.

**Exit gate:** A reader can install the release, run a benchmark, trace a reported number to its raw run, and rebuild the report from the archived results.

## Decisions to revisit with experiment data

- **Optimizer and solver dependencies.** Prototype sparse SAND derivatives and the equality-capable optimizer before committing to large-scale support. Track the memory cost of Jacobian storage and factorization separately from PDE solves.
- **Geometry and performance.** Treat cut-cell conditioning and device execution as distinct milestones. Publish the assembled implicit path before extending it to GPU and use measured results to prioritize that work.
- **Comparability.** Fix benchmark geometry, filtering conventions, residual target, and output metrics before running comparisons. Report local solutions, sensitivity to initial designs, and cases where design and mesh refinements change the result.
