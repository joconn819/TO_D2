# Independent-reference protocol: uniform square with a finite center sink

**Status: initial/final fixed-field references pass.** The independent Q1 assembler matches the application’s uniform `rho=0.1` direct response within 1.46e-12 relative compliance, and matches the archived optimized final-field response within 9.62e-10. See [reference results](heat-uniform-square-center-sink-reference-results.md). The final-field application response is from its optimization solve; an application assembled-direct solve at an arbitrary saved density remains open. Neither result is a literature reproduction or converged optimizer reference. This document freezes the model contract and remaining verification gates.

## Scope and literature relationship

The selected internal problem is `uniform_square_center_sink`, a zero-origin unit square with a uniform heat source and a finite, centered isothermal interval on the left edge. The roadmap cites Dirker–Meyer’s square heat-sink work and its public conference predecessor as motivation. The repository explicitly classifies its current case as an **inspired adaptation, not a reproduction**: it uses a fixed uniform source, a thermal-compliance objective, and a finite-element/SIMP model rather than matching the cited setup’s source, objective, and FE/SIMP discretization. The present repository does not contain a line-by-line parameter transcription or an independent published reference value for that paper. Until those are checked against the paper, do not label results a reproduction or compare them as if they were one.

The relevant existing inputs and evidence are:

- [20-update 80×80 case](../cases/heat-uniform-square-center-sink-80x80-20-iter.json): volume fraction 0.1, OC, SIMP defaults, 20-update cap, matrix-free CG-Jacobi, and 1e-10 requested linear tolerance.
- [Single-update 80×80 case](../cases/heat-uniform-square-center-sink.json): same geometry and load, with volume fraction 0.4 and a one-update budget; it is a smoke input, not a reference.
- [Archived realization run](../docs/assets/data/heat-center-sink-80x80-realization/run.json): reports a separate 20-update 0.1-volume run, thermal compliance 556.25070139 → 33.65699081, gray fraction 0.2703125, and an iteration-limit stop. Its thresholded-solid reanalysis is not the density-field reference response.
- [SIMP/floor comparison](../docs/results.html#heat-floor-comparison): four more 20-update runs. They stop at the iteration cap and are not convergence or optimizer-ranking evidence.
- [Stage 2C scale protocol](scale-512x256-heat-pair-protocol.md): freezes a related 512×256 heat problem, but at a different resolution, filter radius, volume fraction, solver tolerance, and two-update budget. It is not this case’s reference.

## Frozen model contract

The following contract is transcribed from the checked-in case, resolved run, and current input validation/model path. A reference run must record any change as a new case revision.

| Item | Contract |
|---|---|
| Physics and domain | Steady 2D scalar heat conduction on `[0,1] × [0,1]`; canonical zero origin and unit extents. |
| Grid / FE | Uniform `80 × 80` rectangular cells; current application uses Q1 (`FE_Q(1)`) and `QGauss<2>(2)` volume quadrature for this case. |
| Heat input | Uniform volumetric source `q = 1.0` over the domain. With unit area, integrated source power is 1.0 in the repository’s unit convention. |
| Boundary conditions | Left edge `x=0`: zero-temperature Dirichlet only on the sink interval `y ∈ [0.475, 0.525]`, selected using the application’s boundary-face center rule. Remaining boundary faces are insulated. The other three edges are insulated. |
| Material | Solid conductivity `k_s = 1.0`; the archived resolved case uses SIMP `p=3` and conductivity floor ratio `k_min/k_s = 0.001`, i.e. the resolved minimum conductivity is 0.001. Cell conductivity is `k(ρ) = k_min + (k_s - k_min) ρ³`. |
| Design and objective | Initial design is uniform at the target volume fraction. The archived 20-update realization case uses volume fraction 0.1 and thermal compliance `Fᵀu` (the source/load vector dotted with the state). No mean-temperature region or response constraint is active. |
| Optimization settings in the existing screen | OC; two-field density filter; physical filter radius 0.075; move limit 0.2; 20 updates; change tolerance 0 (fixed budget); CPU Serial design backend; matrix-free CG-Jacobi state solve. This is a screening configuration, not a converged benchmark result. |

The heat sink is a finite boundary-temperature patch, not a prescribed heat-flux sink. The source is uniform, not a point or localized hot spot. The two details are part of this case identity.

## Independent reference implementation contract

Create the reference in a separate implementation (proposed location: `benchmarks/heat_uniform_square_center_sink_reference.py`). It must not import `topd2`, the repository’s `Models/Heat` implementation, or its stiffness/response routines. Record the reference language, solver/library versions, source revision/hash, and exact invocation. The reference must expose the density field as an input so the PDE can be checked independently of the optimizer.

### A. Fixed-design PDE reference

1. Assemble the stated steady conduction weak form on the frozen unit-square Q1 grid, with the same uniform source, cell conductivity law, insulated boundaries, and centered zero-temperature sink interval. Document quadrature, DOF ordering, and how boundary faces are selected at the sink endpoints.
2. Solve at least two fields: the uniform initial density at `ρ=0.1` for the archived low-volume case, and one archived final density field. The final-field comparison must use the exact density field and case settings from that run; do not use its thresholded STL or binary mask as a substitute.
3. Report `Fᵀu`, maximum temperature, free-DOF relative residual, integrated source, integrated sink heat rate, and source/sink relative imbalance. Publish the full fields and machine-readable summary.
4. Compare the independent values to an application assembled-direct solve at the same fixed density. The application matrix-free iterative solve is a secondary check, not the independent reference. Define the reported free residual as `||K u - F||₂` over unconstrained degrees of freedom divided by `max(1, ||F||₂)` using the full unconstrained RHS. Require this free residual and source/sink imbalance ≤ `1e-8`; require relative thermal-compliance and maximum-temperature differences ≤ `1e-8` for an identical Q1 mesh, quadrature, coefficient, and boundary-face contract. If exact discretization agreement is not implemented, declare a looser tolerance before running and explain the difference.

The standalone independent assembler and application direct solve now match at the uniform initial density. The archived final 20-update field also matches its saved optimization response under the independent fixed-field solve. The existing `direct-reanalysis.json` / `reanalysis.json` artifacts remain a separate check: they solve the thresholded 374-cell solid-only geometry, not the continuous density field.

### B. Optimization comparison

Once the fixed-design reference passes, add an independent OC/SIMP implementation for the same contract, or explicitly limit the claim to PDE-response reference verification. Freeze the filter kernel, boundary-cell convention, initialization, OC bisection, move limit, stopping test, and density interpolation before comparing trajectories. For a converged comparison, use a 500-update safety cap and stop at maximum design change `≤ 0.01`; a run ending at its cap is reported as fixed-budget and does not pass the convergence gate. The existing 20-update history is a smoke/scale artifact and cannot establish convergence.

For a same-discretization, same-algorithm reproduction, proposed comparison gates are: relative final thermal-compliance difference ≤ 1%; absolute final volume-fraction difference ≤ `1e-3`; and iteration counts differ by no more than five. State these as project comparison tolerances, not tolerances claimed by the cited publication. If the independent reference uses a different mesh, element, filter, or optimizer, replace these gates with a documented, pre-run justification and report the difference rather than tuning tolerances after seeing results. Also compare physical-density fields at cell centers using max and RMS errors after aligning cell ordering, and retain response histories and failure logs.

### C. Reproducibility and archive requirements

The completed reference package should contain:

1. Frozen case JSON and a separate reference-implementation file with its dependency/version record.
2. A run manifest with case/reference hashes, source revisions, exact commands, hardware/backend, thread limits, solver tolerances, stop reason, wall time, peak RSS, and all result paths.
3. Fixed-design reference fields and summaries, optimization history and final density, and a comparison report that labels adaptations and nonconverged runs.
4. Independent checks of the steady-state PDE residual and heat balance, separate from optimizer/gradient checks and separate from solid realization/reanalysis.

Do not overwrite the existing 20-update artifacts when adding a converged reference. Give the new reference and application runs new immutable IDs and keep the current results classified as fixed-budget evidence.

## Acceptance status and known gaps

- **Supported input/model path:** confirmed by `cases/heat-uniform-square-center-sink-80x80-20-iter.json`, `App/main.cc` canonical-domain/benchmark validation, and `Models/Heat.cc` source, sink, and Q1 weak-form path.
- **Existing optimization evidence:** 20 updates at volume 0.1; iteration-limit stop; not converged. The archived realization result also records CPU/CUDA history parity, but that parity is not an independent reference.
- **Existing solid-only evidence:** direct and iterative solid reanalysis agree closely and balance heat, but analyze the thresholded STL geometry; they remain separate from density-field validation.
- **Independent fixed-design reference:** passed for the uniform initial field and one archived final density field; see the results report and raw archive.
- **Independent converged optimization reference:** absent.
- **Literature reproduction:** absent; the current case is explicitly an adaptation.
- **Independent optimization reference:** absent; the current result covers fixed-design PDE responses only.

## Repository sources used

- `PLAN.md` Stage 2 comparison evidence and Stage 8 coverage status.
- `cases/heat-uniform-square-center-sink-80x80-20-iter.json` and `cases/heat-uniform-square-center-sink.json`.
- `docs/assets/data/heat-center-sink-80x80-realization/run.json`, its `resolved.json`, `direct-reanalysis.json`, and `reanalysis.json`.
- `App/main.cc` canonical benchmark/domain and sink validation; `Models/Heat.cc` Q1 heat problem, source integration, boundary selection, and thermal-compliance calculation.
- The repository’s cited thermal references: Gersborg-Hansen et al.; Dirker–Meyer 2013 and its public 2010 predecessor. Their full numerical setups were not re-audited for this protocol; see the explicit adaptation caveat above.
