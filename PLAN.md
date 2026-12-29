# TO_D2 development plan

**December 29 source refinement.** The [refined local AL](benchmarks/rutsch-l-bracket-source-crosswalk.md#uncapped-source-projection-descent) reaches feasible volume 0.26205256 and stops on numerical stagnation. Independent stationarity 0.8704 remains above the qualification gate. The padding convention is still assumed. The earlier feasible descent was interrupted after successive reductions fell below 1e−12; that numerical stop is now automatic. Continue the large 2D runs and audit their final fields.

**December 29 checkpoint — uncapped qualification.** The [2D projected
phase-field alternative](benchmarks/c3-phase-quasi-2d.md) and its independent
audit are implemented. Serialized builds and the full Serial and CUDA suites
pass, with one additional projection-linearization test passing on both.
The 512×256 heat and elasticity jobs continue until numerical convergence or
line-search failure. Their final independent audits remain pending.

For 8.A.2, feasible descent now supports the source inverse projection and
its design bound. An uncapped active-normalized run improved the feasible
volume from 0.27137 to 0.26239 at the latest audited checkpoint. The padding
convention remains an assumption. The source run checkpoints to
`build/qualification-current/source-inverse-checkpoint.json` and the two
large native runs write under `build/qualification-current/`. Continue the
running jobs, audit the final fields, and record their stop reasons. No
optimization evaluation cap is applied to these runs. Preserve the 4 GiB
per-process cap and numerical stopping criteria.

**December 26 checkpoint — 2.C.3 evidence reconciliation.** The
[current audit](benchmarks/c3-current-qualification.md) verifies the 2D
default cases, transferred 3D spectral case and strict plain-CG comparison.
The distinct 2D stress-stack convergence gates remain open.

**December 26 checkpoint — separate bracket compression and transverse loads.**
The [2D and 3D cases](benchmarks/bracket-compression-transverse.md) now
apply compression and transverse resultants in independent solves, with
stress and displacement constraints scoped to their respective states.
Both backends pass independent Q1 response checks and load-isolation
regressions. The final displacement bounds are inactive. These bounded
examples do not qualify stationarity or mesh convergence.

**Current checkpoint.** True-residual CG restarts and projected MMA/RAMP checkpoint restoration are implemented. The projected continuation regression passes on Serial and CUDA. All 368 Serial and 606 CUDA tests pass. The matched 512×256 strict-CG run completed 20 updates with maximum true residual 4.9843e−9. A penalized source continuation plus solid-fraction restoration gives independently verified feasible volume 0.25461321. A refined continuation improves feasible volume to 0.25423379 and stationarity to 0.52104. Guarded refined local descent improves feasible volume to 0.25390478 and stationarity to 0.42277. Precision-based backtracking was interrupted after minimal progress. A temporary 0.001 design bound gives independently verified feasible volume 0.25348571 and original-bound stationarity 0.04242, complementarity 0.03278. The 0.0001-bound search improves feasible volume to 0.25336756 and original-bound stationarity to 0.04290. The original-bound continuation and refined augmented-Lagrangian search
completed without improving the retained field. A maximum-norm multiplier
audit confirms stationarity 0.04290 and complementarity 0.03320. Source
qualification remains blocked by numerical stagnation and the unverified
padding convention. See [the report](benchmarks/true-residual-and-source-padding.md#remaining-source-qualification). A 200-grid load-neighborhood exclusion hypothesis gives feasible volume 0.27084801 with independent state agreement 6.52e−12; extended-precision refinement passes the derivative audit at 3.30e−7, while projected stationarity remains 0.9523. Source padding and stationarity remain open. See [the current report](benchmarks/true-residual-and-source-padding.md).

**Run-budget override, December 25.** The user removed qualification run budgets. Historical caps below describe past runs and no longer constrain new qualification runs. Keep the 4 GiB compilation cap and numerical stopping criteria. The [uncapped qualification report](benchmarks/unbudgeted-qualification.md) records a 3D spectral convergence pass after 39 resumed updates, a matched plain-CG run at up to 31,251 linear iterations, and source-bracket descent that stops without feasible progress. Source stationarity and padding remain open.

**December 25 verification — scoped 3D bracket.** Serialized builds and the full Serial (367/367) and CUDA (604/604) suites pass. The [active transverse bound](benchmarks/scoped-bracket-native-3d.md) and relaxed-control comparison pass. Pages deployment for 3bd5a0b9 succeeded.

**December 25 checkpoint — native scoped 3D bracket.** The [3D true-notch bracket](benchmarks/scoped-bracket-native-3d.md) now solves downward stress and transverse displacement independently, with separate inequalities. Serial/CUDA gradient, feasibility and independent Q1 checks pass. The horizontal case has an inactive displacement bound. The out-of-plane case reaches 195.52 against 200, while the relaxed control reaches 855.66. Both stop at 10 updates. Source qualification remains open.

**December 25 checkpoint — 8.A.2 conservative KS screen.** The [100-evaluation screen](benchmarks/rutsch-l-bracket-source-crosswalk.md#conservative-ks-augmented-lagrangian-screen) produces a feasible field at volume 0.282338 and projected stationarity 0.7644. Independent state and derivative checks pass. The earlier local screen remains better at 0.271372. Source padding and stationarity remain unqualified.

**December 25 checkpoint — 2.C.3 half-move transfer.** The [bounded spectral screen](benchmarks/projected-spectral-phase-3d.md#half-move-transfer-screen) reaches stationarity 0.05626 and change 0.03552 at 60 updates. Independent objective and residual checks pass. The earlier 0.1 move transfer remains closer to the combined gate. No cap was extended.

**December 25 verification — scoped Gmsh loads.** Serialized Serial and CUDA builds pass. The full suites pass 365/365 and 602/602 tests with the reference Python dependencies and `HWLOC_COMPONENTS=-gl`. Independent SciPy Q1 reassembly agrees within 3.5e−12 relative. The [published result](benchmarks/gmsh-scoped-stress-displacement.md) includes load-isolation and bound-sensitivity checks. Pages deployment succeeded for commit 1032721a.

**December 25 checkpoint — scoped Gmsh loads.** The [2D L-bracket](benchmarks/gmsh-scoped-stress-displacement.md) now solves downward stress and transverse displacement separately, with individual constraints and a shared density. Gradient, load-isolation, feasible-history and Serial/CUDA checks pass. Both bounded examples remain iteration-limited. This implementation covers 2D Gmsh; the 3D bracket reference remains separate.

**Full verification checkpoint.** The Serial 364-test and CUDA 601-test suites passed after rerunning two SciPy-dependent tests with the reference environment on `PYTHONPATH`. The portable prototype needs `HWLOC_COMPONENTS=-gl` on this host. See the [verification notes](benchmarks/scoped-stress-displacement-3d.md#full-test-suite).

**Native load isolation.** A new 2D/3D regression changes each load amplitude independently and verifies the other scoped response remains unchanged. Both serialized builds and Serial/CUDA tests pass. Mixed 2D response histories now include the load-case name on every row. See the [3D report](benchmarks/scoped-stress-displacement-3d.md#load-isolation-regression).

**Separate-load bracket examples.** The [2D and 3D reference screens](benchmarks/scoped-l-bracket-reference.md) solve downward stress and horizontal displacement states independently. Both reach their iteration caps. Optional restoration produces negative KS residuals within 100 evaluations. The 3D example uses scaled limits. The [stationarity checks](benchmarks/scoped-l-bracket-reference.md#stationarity-checks) estimate residuals of 0.5024 and 0.6216. Native bracket optimization and stationarity remain open.

**December 25 checkpoint — 2.C.3 projected spectral and transfer screens.**
The [3D spectral report](benchmarks/projected-spectral-phase-3d.md) records
independent audits and CPU/CUDA pilot parity. The transferred large spectral
run reaches stationarity 0.03244 and change 0.01250 at 60 updates. A
spectral-to-spectral transfer reaches 0.02708 and change 0.01980. The
[scaled MMA transfer](benchmarks/mma-scaled-regularization-3d.md) reaches
0.03375 stationarity. Neither qualifies the large case. Preserve the
60-update and 3,000-iteration plain-CG stops.

**Load-case scope safeguard.** Multiple-load elasticity response constraints
now require an explicit `load_case` or `load_aggregation`. The objective
aggregation cannot silently select a constraint aggregation. The [2D example](benchmarks/scoped-compression-transverse.md)
and [3D example](benchmarks/scoped-stress-displacement-3d.md) independently
check compression stress and transverse displacement. The 2D Gmsh L-bracket
now supports a scoped stress/displacement pair on a shared tagged boundary.

**December 25 checkpoint — 2.C.3 independent scaled-MMA stationarity.**
The [independent audit](benchmarks/mma-scaled-regularization-3d.md#independent-stationarity-audit)
reconstructs the large final objective and volume from the exported raw
design. Its projected stationarity estimate is 0.09682 against 0.01,
and the 60-update change remains 0.1. The small pilot estimates 0.00675.
Both serialized builds and scoped constraint regressions pass. Preserve
the large run cap; 2.C.3 remains open.

**December 25 checkpoint — 8.A.2 source projection.** The
[source-schedule screen](benchmarks/rutsch-l-bracket-source-crosswalk.md#source-projection-and-continuation-screen)
checks the inverse physical-density floor and published continuation rate.
At 84 evaluations both constraints remain violated. The final continuation
and padding convention remain unqualified.

**December 25 checkpoint — 8.A.2 additional local screens.** The
[trust-region and scaled local AL screens](benchmarks/rutsch-l-bracket-source-crosswalk.md#trust-region-and-scaled-local-al-screens)
remain within 100 evaluations. Trust descent reaches volume 0.27865 with
stationarity 0.8710. Scaled local AL retains its feasible seed at 0.29266.
Independent checks pass for the retained fields. The earlier local screen
remains better, and source qualification remains open.

**December 25 handoff — remaining qualification.** Tasks 2.D.3 and 2.D.5
have completed their bounded ladder and policy work. The remaining active
tasks are 2.C.3 and 8.A.2.

- **2.C.3** retains the 60-update high-cost 3D stop and 3,000-iteration
  plain-CG stop. The [coarse initial guess](benchmarks/preconditioner-comparison-2d.md#coarse-initial-guess-screen)
  did not qualify the heterogeneous solve. Two overlapping-patch warm
  starts reduce the archived-field residual to about 2e−5 at the same
  3,000-iteration cap. Native failure diagnostics now report true residuals;
  the current native probe stops at 0.41596 against 5e−9. The fixed 2D canonical
  elasticity and heat fields now pass independent stationarity audits.
  The [native CGMG alternative](benchmarks/c3-cgmg-alternative-2d.md)
  completes the matched 20-update case within 32 linear iterations and
  5e−9 true residual. Its final design change remains 0.1.
  A new validated algorithm or changed authorized budget is needed for
  the failed paths. Preserve the existing run stops.
- **8.A.2** retains the [source-grid bracket](benchmarks/rutsch-l-bracket-source-crosswalk.md)
  padding assumption and unqualified optimization stationarity.
  The corrected feasible descent reaches volume 0.28592 with stationarity
  0.8354. The scaled combined screen reaches 0.28388 with stationarity
  0.9105. The stress-only screen reaches 0.27972 with stationarity 0.7275,
  versus the published volume 0.206. The source padding convention remains
  unverified and none of these bounded runs qualifies stationarity. A
  [load/support padding screen](benchmarks/rutsch-l-bracket-source-crosswalk.md#load-and-support-padding-hypothesis)
  tests a convention suggested by the cited filter literature. The
  [local feasible screen](benchmarks/rutsch-l-bracket-source-crosswalk.md#local-feasible-descent-with-active-padding)
  reaches 0.27429 in 62 evaluations. A dual feasibility retry improves this
  to 0.27137 at 100 evaluations, with stationarity 0.7896. Preserve
  the 100-evaluation screens. Further qualification requires a validated
  optimization method within the budget and evidence for the padding rule.
  The [published limit screens](benchmarks/rutsch-l-bracket-source-crosswalk.md#published-limit-combinations)
  cover all three limit combinations and a load/support padding hypothesis. The [academic crosswalk](benchmarks/academic-benchmark-coverage.md)
  records the other case-specific gaps.

The serialized CPU and CUDA-enabled builds pass. Targeted adaptive and
scoped-constraint CTests pass in both builds. The 2D compression/transverse
independent checks and backend comparison pass, as do the benchmark
manifest, release-evidence, report-trace and site-link audits. The
[2D scoped example](benchmarks/scoped-compression-transverse.md) and
[3D example](benchmarks/scoped-stress-displacement-3d.md) use separate
load states and separate response bounds.

**December 25 task reconciliation.** Tasks 2.D.3 and 2.D.5 complete
their stated bounded work. The [uniform h and Q1/Q2 ladders](benchmarks/mbb-q2-independent-reference.md)
and [3D comparisons](benchmarks/3d-q2-32cube-refinement.md) provide
measured refinement evidence. The [adaptive policy](benchmarks/adaptive-frozen-selection.md)
implements and checks bounded h/hp selection, including finite-uniform
energy and gradient gates. These task completions do not establish general
continuum or optimized-topology convergence. Those research questions
remain open. Tasks 2.C.3 and 8.A.2 retain the qualification limits below.

**December 25 checkpoint — 8.A.2 initialization and padding.**
The source specifies uniform physical density 1 initially. Active
normalization preserves it; zero exterior gives a minimum of 0.43651 on
the 200² grid. The [active continuation](benchmarks/rutsch-l-bracket-source-crosswalk.md#initial-density-and-padding-conventions)
still violates both constraints at the 100-evaluation cap. The source's
exterior filter values and final-stage optimization remain unverified.

**December 25 checkpoint — 2.C.3 CG diagnostics.**
Assembled and matrix-free failed solves now report the recomputed true
residual and still reject incomplete solutions. CPU and CUDA-enabled
builds and solver regression tests pass. The
[patch warm-start screen](benchmarks/preconditioner-comparison-2d.md#overlapping-patch-initial-guess)
improves the archived-field residual without meeting tolerance.

**December 25 checkpoint — 2.C.3 scale-aware MMA.**
The opt-in scale-aware regularization passes gradient-unit invariance tests
on Serial and CUDA. The small 3D pilot meets the combined stopping gate at
53 updates. The matched large control and scaled runs both reach the
60-update cap at change 0.1. The large-case convergence gate remains open.
See the [matched report](benchmarks/mma-scaled-regularization-3d.md).

**December 25 checkpoint — 8.A.2 source continuation.**
The uniform-start SDM screen reaches 91 updates and beta 0.13762 within
100 evaluations. Both constraints fail, as independently verified. The
source's final continuation stage is beyond the screen budget. See the
[continuation report](benchmarks/rutsch-l-bracket-source-crosswalk.md#continuation-from-uniform-density).

**December 25 checkpoint — 8.A.2 final-subproblem SDM.**
The source-style projected SDM screen reaches feasible volume 0.2882533
within 100 evaluations. The independent state check passes. The full
continuation and stationarity remain unqualified. See the
[SDM report](benchmarks/rutsch-l-bracket-source-crosswalk.md#final-subproblem-steepest-descent).

**December 25 checkpoint — 8.A.2 local AL.**
The local-constraint screen passes directional checks at beta 5 on 40² and
200². The combined run retains its restored seed; the stress-only run reaches
volume 0.28766. Both stop at 100 evaluations. See the
[local screen](benchmarks/rutsch-l-bracket-source-crosswalk.md#local-augmented-lagrangian-screen).
The source's steepest-descent trajectory and padding convention remain unmatched.

**December 25 checkpoint — 8.A.2 stress-only comparison.**
The stress-only source screen reaches volume 0.27972 and stress utilization
0.99996 within 100 evaluations. Its projected stationarity is 0.7275,
so the published volume 0.206 remains unqualified. Displacement is
unconstrained in this comparison. See the [stress-only report](benchmarks/rutsch-l-bracket-source-crosswalk.md#stress-only-source-comparison).

**December 25 checkpoint — 8.A.2 scaled augmented-Lagrangian screen.**
The scaled screen reaches feasible volume 0.2838834 within 85 evaluations,
but projected stationarity 0.9105 and complementarity 0.6414 remain poor.
Independent reassembly agrees within 2.26e−12 relative. The corrected descent
still has better stationarity. Source padding and optimization qualification
remain open. See the [source crosswalk](benchmarks/rutsch-l-bracket-source-crosswalk.md#scaled-augmented-lagrangian-screen).

**December 25 checkpoint — 8.A.2 augmented-Lagrangian screen.** The
[bounded source-grid screen](benchmarks/rutsch-l-bracket-source-crosswalk.md#augmented-lagrangian-screen)
retains a feasible 0.28845-volume design at 100 evaluations. Its stationarity
and complementarity remain poor. The earlier corrected descent performs
better on volume and stationarity.

**December 25 checkpoint — 2.C.3 plain-CG initialization.** The
[coarse-guess screen](benchmarks/preconditioner-comparison-2d.md#coarse-initial-guess-screen)
passes on uniform density but both guesses hit 3,000 iterations on an
archived heterogeneous field. The coarse guess reduces the true residual
to 2.29e−4 and remains above 1e−8. The historical plain-CG gate stays open.

**December 25 checkpoint — 2.D.5 uniform SQP screen.** The
[bounded SQP fallback](benchmarks/adaptive-frozen-selection.md#uniform-sqp-fallback)
improves the 2D elasticity and 3D heat uniform residuals to 0.0002012
and 0.0014651. Both hit the 120-iteration subproblem cap. Independent
response and derivative checks pass. Neither meets the 1e−4 gate.

**December 25 checkpoint — 2.D.5 uniform stopping fallback.** The
[bounded fallback](benchmarks/adaptive-frozen-selection.md#uniform-stopping-fallback)
checks uniform stationarity before stopping. The 2D heat and 3D elasticity
fixtures pass after switching to uniform analysis. The other two reach
the 240-state cap. Independent responses and directional checks pass.
Adaptive continuum convergence remains open.

**December 25 checkpoint — 2.D.5 uniform stationarity audit.** The
[saved-design audit](benchmarks/adaptive-frozen-selection.md#uniform-stationarity-audit)
finds uniform projected residuals of 0.00133 for 2D heat and 0.01348
for 3D elasticity, despite passing the frozen 1e−4 gate. The uniform
and frozen stationarity criteria must be assessed separately.

**December 25 checkpoint — 2.D.3 published Q2 context.** The
[nine-node literature crosswalk](benchmarks/mbb-q2-independent-reference.md#published-nine-node-comparison)
identifies a published half-MBB refinement sequence and its differing
weight penalization. The dimensional setup and algorithm still require
matching for a numerical reproduction. The project Q2 checks remain
independent verification of the project cases.

**December 25 checkpoint — 2.D.5 uniform-gradient gate.** The
[gradient-gated selector](benchmarks/adaptive-frozen-selection.md#uniform-gradient-gate)
now expands patches until energy and design-gradient errors meet their
specified finite-uniform-reference tolerances. Serial and CUDA-build
replay tests pass. The six-update screen shows that the tighter gradient
gate can require full uniform refinement. Adaptive optimized and continuum
convergence remain open.

**December 25 checkpoint — 8.A.2 reciprocal screen.** The
[bounded reciprocal approximation](benchmarks/rutsch-l-bracket-source-crosswalk.md#reciprocal-approximation-screen)
reaches feasible volume 0.285295 on the 200² separate-load bracket.
It stops at 100 evaluations with stationarity 0.8672 and complementarity
0.7058. Independent state reassembly passes. Source optimization remains
unqualified.

**December 25 checkpoint — 2.C.3 independent canonical heat audit.** The
[heat repeat](benchmarks/spectral-volume-search.md#canonical-heat-final-field-audit)
matches the 77-update stop. Sparse Q1 reassembly gives a 4.73e−12
relative objective gap and 0.0025975 projected stationarity against
the 0.01 gate. Both fixed 2D canonical final fields now have independent
audits. High-cost and plain-CG qualification remain open.

**December 25 checkpoint — 2.C.3 independent canonical audit.** The
[normal-output repeat](benchmarks/spectral-volume-search.md#limited-memory-quasi-newton-screen)
matches the 541-update elasticity stop. Independent sparse Q1 assembly
confirms the objective to 2.02e−10 relative and projected stationarity
0.0088643 against the 0.01 gate. The remaining high-cost and solver
qualification blockers still apply.

**December 25 checkpoint — 8.A.2 source-grid descent.** The
[bounded constrained descent](benchmarks/rutsch-l-bracket-source-crosswalk.md#source-grid-constrained-descent)
reduces the restored 200² source-grid volume to 0.28592 with both sampled
constraints feasible. It reaches 100 evaluations and stationarity 0.8354.
Source padding and optimization qualification remain open.

**December 25 checkpoint — 8.A.2 exact stiffness.** The
[source-grid pilot](benchmarks/rutsch-l-bracket-source-crosswalk.md#exact-stiffness-and-source-grid-pilot)
runs at 200² with exact SIMP and an assumed zero-exterior filter.
Its constraints remain violated after 200 updates. A separate solid-segment
restoration gives a feasible field at volume 0.28867. The two-load 40²
experiment also passes feasibility at volume 0.64575, with stationarity
residual 0.6851. Source optimization and padding qualification remain open.

**December 25 checkpoint — 2.D.5 vector traction.** The
[fixed-field vector bound](benchmarks/clipped-traction-bound.md#rectangular-vector-traction)
covers axial and transverse rectangular patch tractions in 2D and 3D.
Equilibrium, traction and scalar-reference checks pass. The bounds remain
loose and general adaptive optimized convergence remains open.

**December 25 checkpoint — 2.C.3 MMA line search.** The
[bounded 3D pilot](benchmarks/mma-line-search-3d.md) passes volume and
linear residual checks and decreases the fixed-parameter objective.
Both backends reach 60 updates without meeting the combined gate.
The high-cost run remains stopped.

**December 25 checkpoint — 8.A.2 frozen padding transfer.** The
40² feasible field fails both constraints after transfer to 80² and 160²
under active and zero-exterior filtering. The [transfer study](benchmarks/rutsch-l-bracket-source-crosswalk.md#frozen-design-padding-transfer)
checks the padded derivative and leaves source-matched optimization open.

**December 25 checkpoint — separate 3D load states.** The stress
adjoint now shares the compression state while the transverse displacement
state remains independent. The 20-update example uses 42 instead of 63
state solves. Serial results match the archive and both backends pass
independent response checks. See the [3D scoped constraints](benchmarks/scoped-stress-displacement-3d.md#shared-stress-state).

**December 25 checkpoint — 2.D.5 local spline bounds.** Sparse
assembly reproduces the 16-span result and extends the fixed-field
clipped-load stress reconstruction to 32 spans. The numerical upper
estimate decreases from 0.70114 to 0.57779, with a 0.23856 coarse
lower bound. Seven-point quadrature removes the earlier partition sensitivity in the
base energy. No general continuum certificate follows. See the [bound study](benchmarks/clipped-traction-bound.md).

**December 25 checkpoint — 2.D.3 prismatic optimized ladder.** The
[3D quasi-Newton ladder](benchmarks/prismatic-cantilever-3d.md#quasi-newton-optimized-ladder)
passes independent Q1 response and stationarity checks on 12×6×6,
24×12×12 and the warm-started 48×24×24 grid. Successive compliance
differences decrease from 2.61% to 0.751%. The cold fine run still
misses stationarity at 100 updates. General mesh convergence remains open.

**December 25 checkpoint — 8.A.2 feasible direction.** A
[bounded projected direction experiment](benchmarks/rutsch-l-bracket-source-crosswalk.md#extruded-3d-separate-load-pilot)
reduces the feasible 20×20×2 bracket volume to 0.63398. It stops at
200 evaluations with stationarity 0.6765 and complementarity 0.0252.
The [restoration experiment](benchmarks/rutsch_restored_volume.py) retained
its seed. Source matching and convergence remain open.


**December 25 checkpoint — 8.A.2 separate-load bracket pilot.** The
[bounded two-state pilot](benchmarks/rutsch-l-bracket-source-crosswalk.md#separate-stress-and-displacement-load-pilot)
uses vertical stress and horizontal displacement loads. The warm 40²
field meets both conservative KS bounds at volume 0.68770. An illustrative
20×20×2 extrusion meets both bounds with a thickness-scaled stress limit.
A warm 300-limit run brings both KS bounds within 1.1e−6 of active,
but its projected stationarity residual is 0.594. A scaled-objective
restart returned the same feasible field.
Both reach iteration caps. Padding sensitivity is checked through 160²;
source padding and exact stiffness remain unqualified.


**December 25 checkpoint — 2.C.3 quasi-Newton search.** The
[bounded quasi-Newton screens](benchmarks/spectral-volume-search.md) pass
independent stationarity checks for both two-field physics and robust
projected elasticity on serial and CUDA. Projected heat remains limited at
120 updates. Two-field objectives are worse than the spectral baseline.
The canonical 512×256 elasticity run meets the native combined gate at
update 541 in 2,418 seconds. A normal-output repeat now has an independent
final-field audit, recorded above.

**Remaining qualification blockers, December 25.** Preserve the existing
run stops and resource caps.

- **2.C.3** The fixed two-field 2D defaults now pass native combined
  stopping gates. The high-cost 3D elasticity stack remains capped at
  60 updates, and plain CG reached its 3,000-iteration limit. The new
  search excludes response constraints and continuations. Qualifying
  those stacks requires a validated algorithm change or an authorized
  change to the corresponding budgets.
- **2.D.3** The cold 48×24×24 quasi-Newton run reached its 100-update cap with
  stationarity 0.01529. A prolonged 24-grid seed passes the fine-grid
  combined gate at update 30. Three discrete rungs show decreasing
  response differences. General optimized mesh convergence remains open.
- **2.D.5** The adaptive checks certify comparisons against finite uniform
  references. The available continuum bounds cover restricted loads and
  fields. General clipped-load bounds and adaptive optimized convergence
  remain unproved.
- **8.A.2** The separate-load 3D bracket meets its two KS bounds, but its
  initial projected stationarity residual is 0.594. Feasible direction
  reduced volume to 0.63398 but reached its evaluation cap with residual
  0.6765. A scaled-objective restart returned the same feasible field. Source padding, exact stiffness and
  source-matched convergence remain unqualified. The bounded pilot is
  documented in the [crosswalk](benchmarks/rutsch-l-bracket-source-crosswalk.md).


**December 25 checkpoint — 2.C.3 spectral search.** The
[fixed two-field spectral search](benchmarks/spectral-volume-search.md)
passes the 80×40 elasticity and 80×80 heat screens on both backends.
Large 512×256 heat reaches change and KKT tolerance at update 77.
Large elasticity completes 750 updates with state reuse but remains
iteration-limited despite change 0.00338. The full gate remains open.
The first elasticity run timed out at 3,600 seconds. Keep its stop.
A density-scaled metric fails three of four medium change gates; no large
run was launched for that variant.

**December 24 checkpoint — 8.A.2 volume pilot.** The
[bounded L-bracket pilot](benchmarks/rutsch-l-bracket-source-crosswalk.md#bounded-volume-optimization-pilot)
uses local stress and nodal displacement constraints. The 20² field meets a 0.001
utilization tolerance with a stiffness floor. The 40² field fails both limits at the
200-update cap, including a coarse-to-fine warm start. A conservative KS
comparison produces feasible fields at both resolutions within its caps.
Source matching and native local constraints remain open.

**December 24 checkpoint — 3D separate-state stress reference.** The
[augmented-Lagrangian derivative check](benchmarks/rutsch-l-bracket-source-crosswalk.md#separate-state-augmented-lagrangian-check)
now covers 20×20×2 and 40×40×4 extruded brackets. Independent stress and
displacement load states pass directional checks within 1.3e−7.
Native 3D scoped stress constraints are now supported on the generated-box
MMA path. The [3D scoped stress/displacement example](benchmarks/scoped-stress-displacement-3d.md)
passes independent reassembly and scope controls on both backends. The
warm-started run reaches both bounds at its 80-update cap. Independent
projected stationarity estimates are below 1.3e−6 for this discrete case.
The runner scope trace and native derivative checks pass in CTest on both
backends. Source-matched local constraints remain open.

**December 24 checkpoint — 8.A.2 separate-state AL derivative.** The
[independent two-state reference](benchmarks/rutsch-l-bracket-source-crosswalk.md#separate-state-augmented-lagrangian-check)
checks stress and displacement penalties with separate states and adjoints
through 160². Directional error is below 4.2e−7. Native local constraints,
padding and source optimization remain open.

**December 24 checkpoint — 8.A.2 relaxed stress reference.** The
[independent center-stress and adjoint reference](benchmarks/rutsch-l-bracket-source-crosswalk.md#independent-relaxed-center-stress-reference)
passes directional checks on 20²–160² grids. Native local constraints and
source-matched volume optimization remain open.

**December 24 checkpoint — 8.A.2 source setup.** The
[Rutsch L-bracket fixed-field check](benchmarks/rutsch-l-bracket-source-crosswalk.md#fixed-field-setup-check)
matches the specified geometry, resultant and plane-stress material on
20²–160² grids. Native and independent compliance agree within 2.3e−10 relative.
Source-matched constrained volume optimization remains open.

**December 24 checkpoint — 2.D.5 nested clipped-load bound.** The
[48×24×24 primal refinement](benchmarks/clipped-traction-bound.md#further-nested-primal-refinement)
raises the frozen-field lower bound to 0.25240705. The 0.70113798 stress
upper bound remains loose. The 4 GiB capped solve passes equilibrium
checks. General continuum and optimized convergence remain open.

**December 24 checkpoint — two-field OC safeguard.** The
[fixed-SIMP study](benchmarks/two-field-oc-line-search.md) adds density-filtered
2D heat and elasticity to the opt-in native line search. Independent
reassembly and Serial/CUDA parity pass. The 32×16 elasticity and 16×16 heat
cases meet the combined change and stationarity gates in 62 and 104 updates.
The 80×40 and 80×80 screens reach their 120-update caps. The canonical 2.C.3
qualification remains open. Preserve the stops and existing large-run budgets.

**December 24 checkpoint — L-bracket source matching.** The
[published example crosswalk](benchmarks/rutsch-l-bracket-source-crosswalk.md)
records the source geometry, boundary data, stress relaxation, filtering
and optimization settings. Existing bracket results remain adaptations.
Source-matched qualification remains gated on Stage 2.

**December 24 checkpoint — 3D compression and transverse loads.** The
[Cartesian traction example](benchmarks/compression-transverse-3d.md)
selects compression compliance and transverse displacement from separate
states on both backends. Independent Q1 checks pass. The final bound is
inactive and the tight first-step control violates the nonlinear bound.
3D stress constraints remain open.

**December 24 checkpoint — named 3D displacement.** The
[3D cantilever](benchmarks/named-displacement-3d.md) selects compliance and
displacement from separate vertical-traction states. Independent Q1 checks
and scope controls pass on Serial and CUDA. The tight first-step control
has a positive nonlinear residual. 3D stress remains unsupported on this path.

**December 24 checkpoint — scoped constraint stationarity.** The
[independent finite-difference audit](benchmarks/scoped-compression-transverse.md#independent-stationarity-estimate)
finds a projected Lagrangian residual of 0.005153 on the warm-started
8×4 compression/transverse design in both backends. Both constraints and
volume are active. Source matching and mesh qualification remain open.

**December 24 checkpoint — native projected elasticity OC.** The
[opt-in line search](benchmarks/native-elastic-oc-line-search.md) passes
Serial and CUDA independent reanalysis on a 32×16 single-load cantilever.
It reaches the 0.01 projected-stationarity gate in 44 updates. Fixed OC
remains move-bound at its 120-update cap. The canonical 2.C.3 gates remain open.
A bounded 80×40 screen reaches its 120-update cap with stationarity 0.35946
on both backends. The stopped screen was not extended.

**December 24 checkpoint — native projected heat OC.** The
[opt-in line search](benchmarks/native-oc-line-search.md) passes Serial and
CUDA reanalysis and a projected-stationarity stop check. The 120-update
example remains iteration-limited. The canonical 2.C.3 gates remain open.

**December 24 checkpoint — 2.C.3 line-search pilot.** The
[projected RAMP pilot](benchmarks/c3-projected-ramp-line-search.md) resolves
a small-grid elasticity OC two-cycle with an Armijo safeguard. Heat reaches
its 240-evaluation budget. The production optimizer and canonical large
qualification gates remain open.

**December 24 checkpoint — both scoped constraints active.** A
[warm-started compression/transverse example](benchmarks/scoped-compression-transverse.md)
finishes with both constraints active on Serial and CUDA. An independent
first-step MMA check exercises both bounds and volume. The fixed-budget
run remains iteration-limited.

**December 24 checkpoint — nested clipped-load primal bound.** The
[fixed-density ladder](benchmarks/clipped-traction-bound.md) raises the
lower bound to 0.24830 on 24×12×12. The 0.70114 upper bound remains loose.

**December 24 checkpoint — spline clipped stress.** Locally supported
[Airy spline corrections](benchmarks/clipped-traction-bound.md) reduce the
archived prismatic upper bound to 0.70114 at 16 spans. The lower bound is
0.23856 and the gap remains too large to certify convergence.

**December 24 checkpoint — degree-six clipped stress.** Shifted Legendre
Airy enrichment reduces the [prismatic upper bound](benchmarks/clipped-traction-bound.md)
to 1.24849. The lower bound remains 0.23856, so the bound still cannot
certify convergence.

**December 24 checkpoint — clipped stress enrichment.** Degree-four Airy
corrections reduce the [prismatic compliance upper bound](benchmarks/clipped-traction-bound.md)
from 4.08128 to 2.00702. The lower bound remains 0.23856. The gap
is too large to certify convergence.

**December 24 checkpoint — clipped traction bound.** The
[admissible stress construction](benchmarks/clipped-traction-bound.md)
covers the rectangular clipped end shear and matches the archived
12×6×6 Q1 response. Its upper bound is very loose, so it does not
qualify mesh convergence or stress constraints.

**December 24 checkpoint — continuum energy bounds.** The
[Equilibrated bounds study](benchmarks/equilibrated-continuum-bounds.md)
brackets fixed-field heat compliance in 2D and 3D with admissible fluxes.
It also brackets elasticity for a tapered end-shear fixture using
statically admissible stresses. The bounds do not cover the general
native clipped-load elasticity problem or prove optimized convergence.

**December 24 checkpoint — 2.D.5 energy-controlled policy.** The
[adaptive energy policy](benchmarks/adaptive-energy-policy.md) expands
ranked patches until the selected Q1 solution meets a relative squared
energy tolerance against uniform refinement. Both builds pass tolerance,
expansion and replay checks in 2D and 3D. The reference solve is required
at each evaluation. The policy certifies the finite nested comparison only.

**December 24 checkpoint — fixed-patch case runner.** The case runner
accepts explicit patch parents in a refinement schedule. The
[example](cases/local-heat-fixed-patch.json) and replay tests cover both
physics and dimensions on Serial and CUDA builds. The
[study](benchmarks/adaptive-frozen-selection.md) records the remaining
stationarity and uniform-reanalysis limitations.

**December 24 checkpoint — projected adaptive optimization.** A
[projected spectral-gradient study](benchmarks/adaptive-frozen-selection.md)
reaches the frozen stationarity gate for 2D heat and 3D elasticity.
Independent uniform reanalysis passes. The other two fixtures exhaust the
240-evaluation budget. Frozen stationarity does not establish adaptive or
uniform convergence.

**December 24 checkpoint — 2.D.5 frozen selection.** Native local transfer
now accepts explicit patch parents. Both builds pass response, gradient and
invalid-selection tests in both dimensions. The
[descent and stationarity study](benchmarks/adaptive-frozen-selection.md)
avoids the 3D heat reselection line-search stall with a guarded frozen mesh.
One 3D elasticity SLSQP subproblem reaches its frozen stationarity gate.
The remaining subproblems hit budgets, and adaptive convergence remains open.

**December 24 checkpoint — 2.D.5 optimized ladder.** The
[adaptive design ladder](benchmarks/adaptive-optimized-ladder.md) compares
centered-patch and uniform optimization on three grids for each physics
in 2D and 3D.
Independent uniform reanalysis passes to approximately 1e-12 relative.
Projected updates remain nonzero after the fixed 20-update budget, so
optimized convergence remains open.

**December 24 handoff — outstanding qualification gates.** The roadmap
retains four in-progress tasks. The following evidence distinguishes verified
work from remaining qualification.

- **2.C.3** — All 164 declared scientific pairs are covered on each large
  grid. The [gate audit](benchmarks/c3-gate-audit.md) records the stopped
  2D optimization runs, the 60-update high-cost 3D elasticity cap and the
  3,000-iteration plain-CG failure. Preserve the existing stops. Further
  convergence claims require a separately authorized budget or a justified
  algorithmic change with new evidence.
- **2.D.3** — Fixed-density Q1/Q2 ladders and independent optimized-field
  checks are archived. The third prismatic optimization reaches its
  100-update cap with change 0.04676. Larger Q2 runs exceed the measured
  [resource envelopes](benchmarks/3d-q2-32cube-refinement.md). No mesh or
  topology convergence certificate has been established.
- **2.D.5** — Native bounded h/hp selectors and the
  [multilevel reference](benchmarks/adaptive-multilevel-reference.md) pass
  discrete checks. The reference eventually reaches uniform resolution.
  General continuum bounds and convergence of adaptive optimized designs
  remain unestablished. The [patch bounds](benchmarks/local-patch-indicator.md)
  cover nested discrete errors only.
- **8.A.2** — The independently checked cantilevers and heat cases remain
  adaptations. Source-matched qualification depends on the 2.C/2.D gates.
  The [separate-load example](benchmarks/scoped-compression-transverse.md)
  verifies independent constraints on generated 2D plane-strain cantilevers.
  The original displacement bound is inactive. The warm-started tighter
  case finishes with both bounds active and remains iteration-limited.

The [192×192 cut-elasticity preflight](benchmarks/cut-elasticity-192-preflight.md)
also exceeds the existing 12,000-DoF guard. Do not launch that solve or restart
the stopped diagnostics without new evidence supporting a revised envelope.

**December 24 checkpoint — scoped constraint literature.** The
[separate-load report](benchmarks/scoped-compression-transverse.md) links
Rutsch, Fina and Freitag (2025) and records the differences in objective,
constraint treatment and geometry. The example remains an internal check.

**December 24 checkpoint — independent constraint controls.** The
[compression/transverse example](benchmarks/scoped-compression-transverse.md)
now checks separate first-step bound relaxations on Serial and CUDA.
Both change the design and agree with independent MMA checks. The final
transverse bound remains inactive in the 80-update example.

**December 24 checkpoint — 2.D.5 multilevel reference.** A bounded
[conforming quadtree study](benchmarks/adaptive-multilevel-reference.md)
checks refinement against uniform Q1 heat and elasticity references.
All four nested errors decrease and reach the finite reference in 8–9 rounds. Inclusion elasticity remains
worse than a nearby uniform rung. The study uses a global fine matrix for
scoring and does not establish production or optimized convergence.

**December 24 checkpoint — 2.C.3 gate audit.** All four large grids
cover 164 scientific option pairs. The [audit](benchmarks/c3-gate-audit.md)
separates pair coverage from capped convergence and solver outcomes.
The convergence gate remains open for the capped runs.

**December 24 checkpoint — single-objective reporting.** Named-load
results now identify the selected objective with `objective_selected` and
omit internal compatibility weights. Separate response constraints retain
their load names. See the [example](benchmarks/scoped-compression-transverse.md).

**December 24 checkpoint — cut-elasticity near-cap comparison.** The
[173×153 fixed-density screen](benchmarks/implicit-elasticity-cut-chebyshev.md)
completes 45 solves. Tuned SSOR remains faster than Chebyshev 6 and 8.
The 192×192 state comparison remains above the existing DoF guard.

**December 24 checkpoint — nested error bounds.** The patch reference now
checks overlap-based lower bounds and coefficient-based two-sided bounds
on the nested discrete error. The upper bound is 2.01–103.28 times the
measured error. Continuum reliability and useful contrast-independent
bounds remain open. See the [derivation](benchmarks/local-patch-indicator.md).

**December 24 checkpoint — cut-elasticity size guard.** The proposed
192×192 ellipse placements each require 15,802 displacement DoFs, above
the existing 12,000 guard. The preflight reproduces archived native counts.
The solve remains blocked pending a measured larger-size envelope. See the
[preflight](benchmarks/cut-elasticity-192-preflight.md).

**December 24 checkpoint — two separate stress limits.** Generated 2D
MMA cantilevers now support two independently scoped KS stress inequalities
alongside volume. Serial and CUDA runs pass independent Q1 and first-step
MMA checks. The [example](benchmarks/two-scoped-stresses.md) remains
iteration-limited and uses sampled regional stresses.

**December 24 checkpoint — centered patch pilot.** A bounded native patch
policy and independent nested Q1 reference cover heat and elasticity in 2D
and 3D. Centered scores capture more fine-space parent energy than weighted
jumps on 15 of 16 frozen fields, with one tie. Four bounded optimized
fields also favor the centered score at the native selection fractions. See the
[report](benchmarks/local-patch-indicator.md). General error bounds and
adaptive convergence remain open under 2.D.5.

**December 24 checkpoint — source-aligned bridge pilot.** The
[quarter-domain pilot](benchmarks/bridge-source-pilot.md) uses the cited slab,
supports, volume, filter radius and penalty sequence on a bounded rectilinear
mesh. Full-domain symmetry, derivative and final-state checks pass. All six
stages reach their 10-update caps. Published topology and convergence
qualification remain open.

**December 24 checkpoint — prismatic mesh ladder.** A third fixed-filter
3D cantilever grid passes independent Q1 response, residual and volume
checks. Its 100-update cap leaves change 0.04676, so 2.D.3 optimized
convergence remains open. See the [ladder](benchmarks/prismatic-cantilever-3d.md#third-fixed-filter-grid).

**December 24 checkpoint — bridge solid volume.** The [bridge screen](benchmarks/bridge-topology-reference.md#volume-limited-connected-solids)
now verifies connected, surface-valid 2D and 3D solid masks at the combined
volume budgets. Four independent sharp-solid reanalyses pass equilibrium.
Fine-grid sampled stress rises and mesh convergence remains open. Continue
8.A.2 source matching and optimization qualification after the 2.C/2.D gates.

**December 24 checkpoint — clean release repeat.** All eight commands from
clean revision `41caf402` passed the numerical audit under the 4 GiB and
3,600 s limits. The [archive](docs/assets/data/clean-release-41caf402/audit.json)
records the results and build identities. The high-cost run reached its update
cap and heat SAND remains nonstationary. The broader academic and convergence
gates remain open. The 6.B.4 snapshot replay remains skipped because its
qualifying trace was unavailable. Do not restart the capped diagnostic.

**December 24 checkpoint — separate load constraints.** A weight-free 2D cantilever example binds compression to regional KS stress and transverse loading to tip displacement. Independent Q1, first-update, ordering and backend checks pass. The 80-update run remains fixed-budget. See the [report](benchmarks/scoped-compression-transverse.md).

**December 24 checkpoint — Stage 8.F.3 report traceability.** The research
report links 15 selected run IDs to their archived artifacts. A new audit
checks those links against the release inventory. Historical provenance
limitations remain recorded. See the [report](benchmarks/research-report.md).


**December 24 checkpoint — Stage 8.F.2 method mesh costs.** The implicit
elasticity NAND/SAND screen now covers 12×6 and 16×8 grids with
per-method times, QP counts, state restorations and conformal reanalysis.
Both SAND runs remain nonstationary. See the
[comparison](benchmarks/implicit-elasticity-method-comparison.md).


**December 24 checkpoint — Stage 8.F.1 conformal elasticity.** The
implicit plate NAND/SAND fields now have four independent conformal
refinements. The responses differ substantially from the cut results
and continue to change. See the
[comparison](benchmarks/implicit-elasticity-method-comparison.md).


**December 24 checkpoint — Stage 8.F.1 implicit elasticity.** A bounded
cut-plate SAND pilot now shares the assembled operator and filtered design
with NAND. Operator derivatives and final state reanalysis pass on both
builds. SAND remains nonstationary at its four-iteration cap. See the
[method comparison](benchmarks/implicit-elasticity-method-comparison.md).


**December 24 checkpoint — Stage 8.B bracket solid stress.** An exhaustive
planar threshold sweep checks every valid in-budget mask for four saved
fields. None meets its regional stress bound. The [report](benchmarks/l-bracket-threshold-limits.md#exhaustive-planar-stress-screen)
records the limits of the threshold rule and the independent Q1 solves.


**December 24 checkpoint — Stage 8.F.2 active displacement realization.**
Independent solid solves at five thresholds on 32×16 and 64×32 meet
the displacement bound for valid masks, but exceed the volume budget.
At 0.5 the response point disconnects. See the
[screen](benchmarks/displacement-constraint-cantilever-2d.md#realized-displacement-and-volume).


**December 24 checkpoint — Stage 8.F.4 clean release slice.** A fresh
checkout at `74dcb26a` built both release targets serially under 4 GiB.
All eight commands passed the numerical audit. The high-cost 3D run
reached its iteration limit and SAND remained short of stationarity.
The full academic release gate remains open. See the
[release evidence](benchmarks/release-evidence.md).


**December 24 checkpoint — Stage 8.F.2 solid quality.** A matched
SLSQP/trust-constr/MMA screen now checks five realization thresholds
for heat and elasticity on two meshes. At 0.5 all elastic attachments
disconnect, and accepted solids exceed the 0.4 volume target. The
[report](benchmarks/classical-solid-quality.md) records each result and
the source changes in heat reanalysis.

**December 24 checkpoint — Stage 2.D.3 Q2 solid refinement.** An independent
matrix-free Q2 solve matches native direct reanalysis through 480×160
and reaches 960×320 under 4 GiB and 3,600 s. Compliance rises 1.14% on the
last refinement. The point-load limit remains unqualified. The native
assembled cap is unchanged. See the [report](benchmarks/mbb-q2-matrix-free-solid.md).

**December 24 checkpoint — native 40³ heat refinement.** Serial and CUDA
complete 60 updates at mean 0.01349648. Independent Q1 agrees within
2.91e−12. The response changes 9.84% from 20³, leaving mesh convergence open.
Both full suites pass with headless hwloc discovery. See the
[study](benchmarks/burger-dirker-meyer-heat.md) and
[checks](docs/assets/data/burger-dirker-meyer-native-20261224/refinement-check.json).

**December 24 checkpoint — Stage 8.F.3 provenance.** The clean-release
runner now records the CMake cache hash, compiler, Python packages and hashes
of resolved runtime libraries. A fixture verifies stable identities.
Dynamic library loads and source revisions of prebuilt dependencies still
need separate provenance. See the [release procedure](benchmarks/release-evidence.md).

**December 24 checkpoint — native source-based heat.** A 20³ 3D NAND MMA mean-temperature case now supports SIMP-dependent heat generation. Serial and CUDA reach the 60-update cap at mean 0.01497024. Independent Q1 reanalysis agrees within 1.2e−11, and directional adjoint checks pass. The published topology and mesh convergence remain unqualified. See the [study](benchmarks/burger-dirker-meyer-heat.md).

**December 24 checkpoint — source-based heat cross-check.** The 50³ finite-volume MMA reference completes under the memory cap. A separate Q1 comparison passes analytical and balance checks but differs by 78.5%, 33.9%, 21.6% and 15.8% at 20³, 40³, 60³ and 80³ for a uniform design. First-order extrapolations differ by 0.50% and remain unqualified. The small sink remains underresolved. See the [study](benchmarks/burger-dirker-meyer-heat.md).

**December 24 checkpoint — published 3D heat formulation.** A bounded independent finite-volume reference implements Burger–Dirker–Meyer conductivity and design-dependent generation, with adjoint and analytical checks on 10³ and 20³ grids. A 50³ moving-asymptote run completes in 49.2 s under the 4 GiB cap. Projected-gradient and separable moving-asymptote runs use 60 updates and a 1-to-3 penalty ramp. The manuscript uses MMA and 50³, so reproduction and native design-dependent source support remain open. See the [reference](benchmarks/burger-dirker-meyer-heat.md).

**December 24 checkpoint — Stage 8.B.4 bracket sampling.** Independent geometric integration confirms the fixed stress region has area 0.5661103649 and extruded volume 0.1132220730. Q1 sample counts match all archived 2D and 3D cases. The excluded corner and continuous peak remain unbounded by these checks. See the [definition](benchmarks/l-bracket-reference-definition.md).

**December 24 checkpoint — Stage 7.A.2 cut conditioning.** A two-cell 1D Nitsche patch with ghost penalty has an analytical condition-number bound of 68.643 over all cut fractions. The native 2D mesh-independent bound remains open. See the [derivation](benchmarks/cut-nitsche-patch-conditioning.md).

**December 24 checkpoint — Stage 8.B.5 bridge deck.** Frozen 2D native designs now have independent Q1 load, moment, reaction and refinement checks. Both levels preserve the −1 force and −2.5 moment; compliance changes by 3.64%. The 3D checks are recorded separately. See the [load verification](benchmarks/bridge-deck-load-verification.md).

**December 24 checkpoint — Stage 2.D.5 indicator validation.** Sixteen deterministic frozen designs cover heat and elasticity in 2D and 3D. Nested energy identities and native selection checks pass. Weighted heat capture improves in seven of eight cases, with a regression on the 3D random field. A general error bound remains open. See the [validation](benchmarks/local-indicator-validation.md).

**December 24 checkpoint — Stage 8.D.3 hotspot optimization and flux.** The 96×64 run extends the optimized two-hotspot ladder. Both backends reach the 150-update cap at compliance 4.16329, with independent Q1 checks. A conservative face-flux reconstruction now balances every cell and the global source on full and optimized densities. Local flux accuracy and topology convergence remain open. See the [optimization](benchmarks/heat-two-hotspots-optimized.md) and [flux reports](benchmarks/heat-flux-recovery.md).

**December 24 checkpoint — Stage 8.D.5 3D active heat response.** A staged 12³ localized-source case reaches the 3.04 mean cap on both backends. Independent Q1 checks pass, with fitted response multiplier 0.264. Normalized stationarity remains 0.02145 and all stages hit their update caps. See the [3D report](benchmarks/heat-mean-active-3d.md).

**December 24 checkpoint — Stage 8.D.5 active heat response.** A skewed
source and local mean-temperature cap produce a binding 2D response at
4.6 on both backends. Independent Q1 checks pass, with a fitted response
multiplier of 0.598 and six free variables. The optimizer reaches its
120-update limit despite a small discrete KKT estimate. Refined active
response and 3D qualification remain open. See the
[report](benchmarks/heat-mean-active-2d.md).


**3D bracket projected KKT.** [The opt-in unit-step stopping metric](benchmarks/bracket-3d-slsqp-reference.md) matches independent projected-gradient fits. Both reference starts stop at update zero at 0.01. The 0.001 minimum-principal run reaches 20 updates above tolerance. Uniform-start convergence remains open.

**Stage 7 derivative contract.** [Implicit derivative capabilities](benchmarks/implicit-derivative-capabilities.md) distinguish fixed-domain heat SAND, elastic NAND and moving-interface gradients. Heat SAND now rejects nonhomogeneous Dirichlet data whose load derivatives it does not expose. Elastic cut SAND and moving-geometry SAND remain unimplemented.

**Stage 7 analytic reinitialization.** [Guarded redistancing](benchmarks/seeded-native-shape.md) passes on three grids for both physics, including rejected trials. Long-run convergence and changing active sets remain open.

**Full verification after seeded shape changes.** [Serialized builds and full suites](benchmarks/full-suite-seeded-shape.md) pass 337 Serial and 571 CUDA-build tests.

**Stage 7 seeded conformal reanalysis.** [Three-level P1 comparisons](benchmarks/seeded-native-shape.md) confirm decreasing seeded heat and elastic compliance. Finest native gaps fall to 1.19% and 1.65% at 65 nodes. Automatic seed selection remains open.

**Stage 7 resolved hole seeding.** [Circular seeds](benchmarks/seeded-native-shape.md) add a closed interface and pass three native heat and elastic descent steps on both builds. Automatic placement and area-matched seed selection remain open.

**Stage 7 analytic descent.** [Heat and elasticity](benchmarks/implicit-heat-discrete-shape.md) pass three native re-solves using analytic contour gradients on 17–33 node grids. Area and active cells are checked. Hole seeding and longer evolution remain open.

**Stage 7 higher-order native comparisons.** [Heat](benchmarks/implicit-heat-discrete-shape.md) and [plane-strain elasticity](benchmarks/implicit-elasticity-discrete-shape.md) pass the 17–33 node order-6 gradient screen on both builds. The default quadrature remains order 2. Exact native quadrature derivatives and changing active sets remain open.

**Stage 7 native bilinear heat screen.** [Analytic contour and native numerical gradients](benchmarks/implicit-heat-discrete-shape.md) differ by 1.10–1.64% in three bounded grids. Exact native quadrature differentiation remains open.

**Stage 7 bilinear compliance.** [Local and shared-node analytic gradients](benchmarks/implicit-heat-discrete-shape.md) match independent heat and elastic re-solves for a curved-cut Q1 cell. Native quadrature and changing ghost faces remain open.

**Stage 7 bilinear boundary derivatives.** [Heat and elastic Nitsche energy directions](benchmarks/implicit-heat-discrete-shape.md) pass independent contour checks. Local compliance contributions are available with fixed ghost faces. Native quadrature differentiation remains open.

**Stage 7 bilinear volume energy.** [Heat and elastic Q1 volume-energy directions](benchmarks/implicit-heat-discrete-shape.md) pass independent integration checks. Boundary and native quadrature derivatives remain open.

**Stage 7 bilinear area derivative.** [The analytic contour derivative](benchmarks/implicit-heat-discrete-shape.md) passes independent cell and grid checks. Native quadrature differences remain measurable, reaching 9.87e−5 in the nodal area-gradient screen.

**Stage 7 reinitialized evolution.** [Three-step native references](benchmarks/implicit-heat-discrete-shape.md) correct area after each reinitialization. Heat rejects the third reinitialization; elasticity accepts all three. Longer evolution and analytic derivatives remain open.

**Full verification after shape sequences.** [Both suites](benchmarks/full-suite-shape.md) pass 311 Serial and 545 CUDA-build tests. Scientific qualification remains open.

**Stage 7 native shape sequence.** [Three-step numerical references](benchmarks/implicit-heat-discrete-shape.md) reduce heat and elastic compliance, with native area correction after reinitialization. Analytic gradients and longer evolution remain open.

**Stage 7 native area descent.** [Numerical nodal references](benchmarks/implicit-heat-discrete-shape.md) decrease native heat and elastic compliance in one fixed-sign step with area error below 1e−10. Analytic native gradients and longer evolution remain open.

**Stage 7 native nodal reference.** [Numerical operator-adjoint gradients](benchmarks/implicit-heat-discrete-shape.md) match directional checks for heat and elasticity on both builds. Analytic native quadrature derivatives remain open.

**Stage 7 polygon descent.** [Area-preserving nodal steps](benchmarks/cut-polygon-q1-variation.md) decrease heat and elastic compliance in two-cell re-solves on both builds. Native implicit evolution remains open.

**Full verification, December 24.** [Serialized builds and suites](benchmarks/full-suite-bracket-nodal.md) pass 305 Serial and 539 CUDA-build tests after the bracket and polygon changes. Scientific qualification gates remain open.

**Stage 7 polygon nodal gradients.** [Local and globally scattered heat and elastic compliance gradients](benchmarks/cut-polygon-q1-variation.md) pass six-node centered-difference checks on both builds. Native implicit quadrature derivatives remain open.

**3D KKT volume safeguard.** [Repeated reference starts](benchmarks/bracket-3d-slsqp-reference.md) pass independent checks with volume-corrected trials. Both objectives reach the 20-update cap above stationarity tolerance.

**2D reference-start KKT stop.** [Volume-corrected trials](benchmarks/bracket-extended-stress.md) allow both builds to reach the native 1e−4 KKT tolerance in nine updates from the SLSQP reference. Uniform starts remain iteration-limited.

**Native 2D KKT stopping.** [The 100-update checks](benchmarks/bracket-extended-stress.md) pass independent sampled bounds and focused tests. Both stress objectives reach the cap at tolerance 1e−4. Native stationarity convergence remains open.

**Native 3D KKT stopping.** [Optional stationarity stopping](benchmarks/bracket-3d-slsqp-reference.md) is implemented and tested. Both 20-update cases reach the cap at tolerance 0.01. The normalized stationarity remains 0.229 and 0.151.

**Native 3D KKT screen.** [Independent raw-design diagnostics](benchmarks/bracket-3d-slsqp-reference.md) give projected stationarity norms of 1.72e−4 and 3.79e−4 after ten native updates. Stationarity-based stopping remains open.

**3D native SLSQP-start screen.** [Ten-update native runs](benchmarks/bracket-3d-slsqp-reference.md) agree across builds within 4e−12 in density. Final KS values use the existing feasibility tolerance. Native stationarity remains open.

**Stage 7 polygon elasticity adjoint.** [The two-cell plane-stress solve](benchmarks/cut-polygon-q1-variation.md) passes a compliance direction check with a fixed ghost face. Native implicit assembly and changing active sets remain open.

**Stage 7 polygon ghost-face check.** [A two-cell heat adjoint](benchmarks/cut-polygon-q1-variation.md) passes with a fixed full-face ghost penalty. Native implicit quadrature and changing active sets remain open.

**Stage 7 polygon compliance adjoint.** [A scalar cut-polygon solve](benchmarks/cut-polygon-q1-variation.md) verifies the assembled compliance direction including the source derivative. Native implicit quadrature and ghost derivatives remain open.

**Stage 7 elastic Nitsche direction.** [Plane-stress polygon traction derivatives](benchmarks/cut-polygon-q1-variation.md) pass centered-difference checks on both builds. Native implicit assembly derivatives remain open.

**Stage 7 scalar Nitsche direction.** [Polygon boundary derivatives](benchmarks/cut-polygon-q1-variation.md) include basis motion, normal variation and segment measure. Both builds pass centered-difference checks. Native implicit assembly derivatives remain open.

**Stage 7 Q1 volume directions.** [Heat and plane-stress elasticity stiffness directions](benchmarks/cut-polygon-q1-variation.md) match independent polygon quadrature differences on both builds. The native cut quadrature, Nitsche and ghost derivatives remain open.

**Stage 7 polygon integral directions.** [Nodal area gradients and fixed-integrand directions](benchmarks/cut-cell-variation.md) pass triangulation and difference checks. PDE quadrature, Nitsche and ghost derivatives remain open.

**Stage 7 cell polygon area.** [Local area directions](benchmarks/cut-cell-variation.md) match centered differences and conformal triangulation, including resolved saddles. PDE cut-volume quadrature derivatives remain open.

**Complete verification.** [Serialized builds and full suites](benchmarks/full-suite-cut-variation.md) pass 302 Serial and 536 CUDA-build tests after the cut-cell geometry changes. Scientific qualification gates remain open.

**Stage 7 cut-cell variations.** [Analytic geometry directions](benchmarks/cut-cell-variation.md) cover edge crossings, segment quadrature and bilinear normals for fixed topology. Both builds pass focused checks. Cut-volume and PDE assembly derivatives remain open.

**3D minimum-principal diagnostic.** [The repaired reference](benchmarks/bracket-3d-slsqp-reference.md) satisfies the −125.5 bound on both builds. SLSQP reached its iteration limits and native stationarity remains open.

**3D bracket local diagnostic.** [Two bounded SLSQP runs](benchmarks/bracket-3d-slsqp-reference.md) reached their iteration limits. A small feasibility correction yields KS 147.99999 and projected stationarity 1.69e−4. Both native builds verify the fixed response. Native convergence and trajectory parity remain open.

**2D bracket local reference.** [Independent SLSQP continuation](benchmarks/bracket-extended-stress.md) reaches compliance 404.87 with projected stationarity 3.55e−6. Native fixed-design gradients match. Native MMA stationarity and 3D scale qualification remain open.

**2D stress KKT diagnostic.** [Independent projected residuals](benchmarks/bracket-extended-stress.md) show the change-stopped design is not stationary under the reported scaling. The 100-update designs have smaller residuals. A stationarity-based stop remains open.

**2D stress change-stop check.** [Direct-solve probes](benchmarks/bracket-extended-stress.md) pass independent bounds. The change-stopped pair matches at update 45. The fixed-budget pair still diverges, and stationarity is unverified.

**2D shared-design gradient check.** [The saved update-74 design](benchmarks/bracket-extended-stress.md) matches independent stress gradients within 2.01e−11 on both builds. The source of trajectory drift remains open.

**2D stress solver tolerance.** [The tighter solve](benchmarks/bracket-extended-stress.md) reduces the 100-update density gap to 0.00479. Both bounds pass independent reanalysis. Trajectory parity remains open.

**2D stress line-search diagnostic.** [Candidate traces](benchmarks/bracket-extended-stress.md) locate the first different accepted step at update 75. Each traced history reproduces its original run. The source of earlier response differences remains open.

**Extended stress checkpoint.** [100-update probes](benchmarks/bracket-extended-stress.md) pass 2D minimum-principal parity and independent sampled bounds. The 2D maximum trajectory diverges. Both 3D Serial probes timed out at the 300 s cap, so CUDA pairs remain skipped.

**Minimum-principal warm start.** [The lower-bound case](benchmarks/bracket-warm-start.md) passes independent sampled-stress checks on both builds. The 40-update trajectory still fails parity.

**3D bracket warm start.** [A stress-reduced initial design](benchmarks/bracket-warm-start.md) enables a tighter conservative bound of 148. Both builds pass independent sampled-stress checks. The 40-update runs remain iteration-limited and fail trajectory parity.

**Conservative bracket bounds.** [Matched 2D and 3D pilots](benchmarks/bracket-conservative-40.md) pass independent sampled-stress bounds. The 2D pairs pass backend parity and the 3D pairs still fail trajectory parity. Continuous stress and convergence qualification remain open.

**Updated full-suite checkpoint.** [Both complete builds](benchmarks/full-suite-verified-20261224.md) pass 301 Serial-build and 535 CUDA-build tests, including the new discrete shape checks. Remaining scientific qualification gates stay open.

**Stage 7 discrete elasticity direction check.** [The sparse operator export](benchmarks/implicit-elasticity-discrete-shape.md) verifies compliance directions including Nitsche and ghost terms against solved differences on both builds. Analytic nodal shape gradients remain open. The existing DoF cap prevents the 129-node case.

**Stage 7 discrete heat direction check.** [Assembled-operator directional checks](benchmarks/implicit-heat-discrete-shape.md) include cut, Nitsche and ghost terms and agree with solved finite differences on both builds. Analytic nodal PDE shape gradients and topology changes remain open.

**Stage 5 sampled stress checkpoint.** [3D bracket output](benchmarks/bracket-sampled-peak.md) now reports the sampled extreme and signed KS gap. Both builds pass focused tests and the two aggregation screens. Continuous stress bounds and optimization convergence remain open.

**Full-suite checkpoint, December 24.** [Both builds and test suites](benchmarks/full-suite-20261224.md) pass under the serialized build protocol. Linux links isolate standalone Kokkos symbols from deal.II after a Valgrind teardown finding. The heat SAND build trajectories reach different stationary objectives. Remaining stage gates retain their existing limits.

**Stage 7 seeded-hole check.** The updated normal-speed path passes the heat hole evolution CTest on both builds. [Conformal reanalysis](benchmarks/levelset-holes-normal-speed.md) records a 1.37% finest-grid cut gap.

**Stage 7 normal-speed checkpoint.** [The level-set update](benchmarks/levelset-normal-speed.md)
includes the gradient norm for physical normal speeds. The scale-invariance
test and heat/elasticity evolution CTests pass on both builds. Three-step
conformal pilots pass their existing gates. General contour convergence
and exact discrete shape derivatives remain open.

**Stage 5.B principal-stress checkpoint.** [Device principal responses](benchmarks/bracket-device-principal.md)
now share the tested eigensystem with host evaluation. Both builds pass
three bracket tests. Maximum/minimum two-update runs match Serial histories
within 1e−6 and record zero solve D2H. Remaining Stage 5 qualification
and later plan tasks stay open.

**Stage 8 evidence check.** The release inventory includes the device KS
report and archive. The bracket archive checker verifies 41 history rows,
512 density cells, the final KS value and the recorded bounds. The profile
checker also guards mask reuse and unexpected transfers. Both checker
test suites pass. The archive check validates consistency with the recorded
independent audit and does not repeat the finite-element solve.

**December 24 checkpoint — Stage 5.B device KS.**
[Device KS](benchmarks/bracket-device-ks.md) retains von Mises weights
on the execution space. The two-update profile records 36,864 D2H bytes
and one 32,768-byte mask upload. Both builds pass three bracket tests,
and the 40-update CUDA result passes independent reanalysis. Principal
stresses still use host sampling and assembly. Continue Stage 5.B
profiling and scale qualification within the existing budgets.

**December 24 checkpoint — Stage 5.B device von Mises.**
[Portable response](benchmarks/bracket-device-vm.md) evaluates samples
and assembles the adjoint RHS on the execution space. Both builds pass
bracket tests and the 40-update CUDA result passes independent reanalysis.
Solve D2H is zero, but sample readback and weight upload each cost 98,304
bytes outside named regions. Next keep the KS reduction and weights on
the execution space and measure total transfers. Principal stresses
remain on the host path.

**Stage 5.B host contraction cleanup.** Portable bracket gradients now use the existing execution-space energies directly, avoiding redundant host FEValues contractions. Serial and CUDA stress and principal-stress tests pass. Device stress sampling and adjoint assembly remain open.

**Stage 5.B sampling experiment.** A portable strain readback prototype
passed Serial and CUDA stress and principal-stress tests. It requires
512 × 8 × 6 × 8 = 196,608 bytes per evaluation versus 21,384 bytes for
the displacement. The prototype was discarded. Retain the cross-energy
implementation and move stress reduction and adjoint RHS assembly onto
the execution space together before removing displacement readback.

**Stage 5.B cross-energy checkpoint.** [Device contraction](benchmarks/bracket-cross-energy.md)
halves 3D bracket solve D2H from 128,304 to 64,152 bytes. It adds a
12,288-byte cross-energy readback. Both builds pass three bracket tests.
The 40-update CUDA result passes independent reassembly. State stress
sampling and adjoint RHS assembly still run on the host.

**Stage 5.B transfer guard.** The portable profile checker can reject recorded D2H transfers outside named regions with `--no-outside-d2h`. Eleven checker tests pass. The profiler records explicit non-scalar copies only. The current 3D bracket still copies state and adjoint in solve regions. Implement the device response and verify gradients against assembled references before enabling the residency gate.

**Stage 5.B setup regression.** The CUDA 3D bracket profile records one setup across three evaluations. The profile checker now accepts an explicit setup count and tests mismatches. The [reused profile](docs/assets/data/bracket-repeatability-20261223/reused-profile.json) still records 128,304 solve D2H bytes. Device stress response remains open.

**December 23 checkpoint — Stage 5 bracket options.**
[Bounded option checks](benchmarks/bracket-portable-options.md) pass on
both builds. The 2D stress case agrees for CG, CG-Jacobi and portable
operator spelling. Plane-strain stress constraints remain rejected.
The 3D portable case passes on both builds. Next profile the remaining
stress state/adjoint traffic before implementing device response work.

**December 23 checkpoint — Stage 5 bracket repeatability and setup.**
[Replay and profiling](benchmarks/bracket-repeatability.md) show byte-identical
2D and 3D CUDA bracket histories and fields with opt-in coloring and ordered
filter transpose. The 3D optimization retains its operator across evaluations.
Both builds pass six focused tests. State and adjoint transfers remain.
Continue Stage 5.B profiling and residency work under existing scale stops.

**December 23 checkpoint — Stage 5 stress bracket coloring.**
[Coloring replay](benchmarks/bracket-coloring-replay.md) on the CUDA
build reproduced both conservative stress brackets byte for byte with
`TOPD2_ELASTICITY_COLORING=1`: 20×20 (2.53 s) and 20×20×2×40
(70.73 s). The common colored baseline and uncolored repeat still
differ by 0.003225 in 3D. The point-filter transpose is a deterministic
reverse gather, and one 3D bracket mesh/operator is reused per
optimization. Focused Serial and CUDA CTests pass with coloring enabled;
the 300 s per-case replay cap and prior scale stops remain. Two remaining
elasticity cells are protocol-limited rather than solver-quality failures:
production 2D 512×256 elasticity projects to 6067 s from its 3,000-iteration
Serial pilot (5927 s after the execution-space energy update), and the
December 20 high-cost elasticity pilots took 568.64 s (2D) and 183.47 s (3D)
on Serial, above the 180 s pilot eligibility threshold; both full pairs were
skipped. Do not rerun either pair under the standing 3600 s protocol without
an explicit budget decision. Next continue Stage 5 production scale and
convergence qualification.

**December 23 checkpoint — 4.D.5 native state and adjoint.**
[Serial classical pilots](benchmarks/trust-region-cantilever.md) pass
eight independent audits per build. Maximum relative final compliance
difference between builds 3.92e−7. SciPy still drives both methods and
supplies trust-constr with an independent Hessian. Keep the 128-cell cap.
489 Python and 10 Serial / 16 CUDA-build focused CTests pass. Next
Stage 5 test opt-in graph coloring for both CUDA stress brackets. Preserve
the 300 s replay cap per case and prior scale stops.

**December 23 checkpoint — 4.D.5 classical thermal compliance.**
[Serial SciPy comparison](benchmarks/trust-region-cantilever.md).
SLSQP and trust-constr pass 8×4 and 16×8 applied-flux heat cases
and both original cantilevers. All eight exports pass reassembly and
40% volume checks. Largest thermal Hessian directional error 2.02e−8.
Heat ranking reverses across grids. All 489 Python tests pass. ESO
Pages deployed. Four native MMA controls match initial compliance to 1e−9 and
exported-field reassembly to 1.66e−8. Each reaches 300 updates.
Next 4.D.5 address native optimizer integration. Keep the 128-cell reference cap and
previous large-grid stops. Stage 5 includes the CUDA bracket replay gap.

**December 23 checkpoint — 4.D.4 ESO target stopping.**
[Checks](benchmarks/eso-removal.md). Both builds and all 488 Python
tests passed. Six histories pass parity and all fields match. The
80×40 pilot stops at update 30 with compliance 3.33558 and two components.
Identity filtering leaves 55 components. Count-based reporting fixes
full-volume roundoff without relaxing the collector. The BESO audit
deployed successfully. Direct ESO rejection, tie-breaking and monotone removal tests now
pass Serial and CUDA. The disconnected failures remain archived. Qualified BESO
comparison remains blocked. Continue 4.D.5 independently.

**December 22 checkpoint — 4.D.3 connected BESO remains experimental.**
[Width audit, traction fix and reproduction](benchmarks/beso-width-audit.md).
Binary marking, seeded growth, preflight and solid tags now use positive
face overlap. An incomplete traction strip fails solid profile input.
All four current 128×64 and 192×96 profiles retain the full patch without
repair and integrate −0.2. Five stable updates were required. All four
hit 120 still using every swap. The 0.0004 penalty raised compliance by
1.43% and 0.40% and perimeter by 23.1% and 1.93%. No resolved narrowing.
SciPy independently verifies the internal and exterior-aware widths.
On archived 256×128 masks, 31→23 cells internally becomes 15.12→19
including the exterior. The historical 128×64 pair lacks partially
loaded rows 25 and 38. Use those fields for geometry checks only.
Keep the penalty off and the density-weighted filter selected. Preserve
the failed controller and large-grid stops. Python 486 passed. Connected
unit tests passed on both backends. Both 128×64 CUDA histories pass
parity with byte-identical profiles. 24 Serial and 41 CUDA-build
app checks passed. The 4.D.2 Pages deployment succeeded.
Next 4.D.4 add ESO target-count stopping and rejection tests, verify
monotone removal, mapping, move and volume limits and compare with
experimental BESO. A qualified BESO comparator remains unavailable.
Continue 4.D.5 independently.

**December 22 checkpoint — 4.D.2 multi-load GCMMA.**
[Independent trials, matched MMA and reproduction](benchmarks/gcmma-loads.md).
Both 2D compliance paths reuse the same trial and accepted evaluation.
This fixes omitted top-level heat fluxes. Named clamps, weights, maxima,
signed flux and sink overrides pass independent reassembly. Six first
steps match trial counts and fields to 1.12e−7. Each backend completed
16 cases with 899 solves, identical exported densities and matching
histories. At 20 updates GCMMA improves four objectives but needs
94–140 solves versus 42. Worst mechanical compliance favors MMA.
Keep the one volume inequality, identity or two-field mapping and
other current restrictions. All eight completed A/B histories replay
exactly per backend. Python 482 passed, 35 distinct Serial and 74
CUDA-build CTests passed. The 4.D.1 Pages deployment succeeded.
Next 4.D.3 freeze the connected BESO stability and solid checks before
a matched 192×96 intermediate grid, keeping 0.075 m density weighting
and the experimental 0.1875 m width window. Do not retune the failed
local-fraction controller or scale to a larger problem on a failed gate.
Then address 4.D.4 ESO and 4.D.5 classical reference coverage.

**December 22 checkpoint — 4.D.1 capability preflight and MMA replay.**
[Registry](benchmarks/optimizer-capabilities.md) and [checks](benchmarks/mma-dual-replay.md).
All seven methods have generated constraint kinds, design bounds,
derivative and solver metadata. Preflight counts response inequalities
plus volume. MMA coordinate searches now reduce just the target residual
and stop at floating-point bracket stagnation. Full sweep gates remain.
On each backend 17 completed cases and 3 move rejections replay exactly.
Worst-case CUDA wall time falls from 138.89 to 17.81 s. Paired bracket
runs pass independent regional stress checks. Serial histories match.
CUDA densities differ by 1.72e−6 in 2D and 0.00641 in 3D. Even repeating
the old executable changes the 3D field by 0.00165. Investigate determinism
under Stage 5. Python 481 passed. MMA standalone tests pass in both builds.
34 distinct Serial application tests pass. 63/64 CUDA-build tests pass.
The CPU heat SQP case under the CUDA build stops at 679 instead of 536
and objective 10.6193 instead of 10.1130. The old CUDA build matches
679 steps exactly. Both pass independent Q1 reassembly. Keep the pinned
test and track cross-build variability under SAND. A/B Pages deployed.
Next 4.D.2 extend GCMMA to 2D multi-load compliance for both physics,
reuse candidate and accepted-state definitions including boundary fluxes,
then verify first steps and matched MMA histories. Preserve prior stops.

**December 22 checkpoint — 4.C.5 native A/B acceptance example.**
[Method, independent replay and archive](benchmarks/native-ab.md).
The same 8×4 field satisfies the declared A regional cell-center KS and
B corner displacement limits at the first change stop (27) and fixed
cap (80). The latter gives 2.04987/2.05 and 64.9743/65 at 0.399826
volume. Denser Gauss samples expose a 2.288 peak. At 16×8 fixed-field
replay, the peak is 2.913 and displacement 70.225. The original bounds
with Gauss sampling fail the MMA move test on both grids. Keep these
adverse cases and the 128-cell independent reference limit. This passes
the discrete A/B example only. Each backend completed eight controls
with 484 linear solves. All exported densities agree, though update 80
misses strict history parity. All 478 Python tests, 14 Serial and 23
CUDA-build CTests pass. The previous Pages deployment succeeded.
Next 4.D.1 record method bounds, derivative requirements and subproblem
solvers, and check actual response counts and kinds in compiled preflight.
Then reduce redundant constrained MMA bisection work and recheck all
prior adverse controls. CUDA spends 41.18 of 41.94 s inside updates here.
All prior run stops and memory limits remain in force.

**December 22 checkpoint — 4.C.5 independent load scopes.**
[Case syntax, adverse controls and archived checks](benchmarks/elasticity-load-scopes.md).
Named or maximum compliance and separately scoped displacement and stress
limits now run through 2D native MMA. The 80-update cases pass final
checks. Intermediate overruns reach 12.61%. A separate final design
misses stress by 2.34%. Independent finite differences plus a primal
MMA solve match the first step to 4.95e−8. Two strict trajectory checks
fail despite identical exported fields. The 32-variable worst-case
update takes 137.98 s of 138.89 s CUDA wall time. Investigate excessive
dual reductions under 4.D. Python 476/476. CTest 11+3 Serial and 20+3
CUDA build pass, including both L-bracket dimensions. Previous Pages
deployment succeeded. Next implement the Stage 4 A/B example natively
with separate support faces, traction vectors and a regional KS limit.
The existing CPU SLSQP reference uses cell-center samples and a KS rate
of 30/10. At uniform 0.4 the independent responses are 127.21184,
2.065973 and 27.46576. Retain the 128-cell dense reference cap, the
one-hour large-run stops and all earlier solver limits.

**December 22 checkpoint — 4.C.3–4 matrix-free displacement.**
[Operator comparison and reproduction](benchmarks/displacement-iterative.md).
2D projection and magnitude objectives and bounds now use native CPU Q1
CG, Jacobi and multigrid, plus legacy host Q1/Q2 CG and Jacobi. Reuse
each operator and preconditioner for the adjoint. The archived 52 cases
pass independent Q1/Q2 checks with 988 solves and a maximum response
gap of 2.83e−8. No time or convergence claim. Python 474/474, CTest
13/13 Serial and 22/22 CUDA build. Heat deployment succeeded. Next
4.C.5 independent named or worst-case displacement and stress limits
on the same two-load design. Keep the earlier resource stops in force.

**December 22 checkpoint — 4.C.2 generated heat fluxes.**
[3D boundary report and reproduction](benchmarks/heat-boundary-flux.md).
Translated assembled Q1 box tests cover all five available faces, signed
fluxes, sink overrides and single, weighted and worst-case objectives.
Serial and CUDA agree with independent OC replay to 3.0e−8 in density.
The controlling case switches and the maximum rises on the last step.
These are three-update integration tests. No sharp flux replay yet.
Python 473/473, targeted CTest 6/6 Serial and 12/12 CUDA build, both 2D
flux regressions pass. Previous Pages deployment succeeded. Next 4.C.3
native matrix-free displacement, then 4.C.4–5 response combinations.
Prior budget stops remain in force.

**December 22 checkpoint — 4.C.1 worst-case stopping check.**
[Report and independent descent test](benchmarks/worst-case-elasticity-2d.md).
Corrected swapped optimizer labels in the previous text. Both backends
give OC 11.54777 and MMA 9.14738 at update 20. At 124 updates MMA
meets 0.01 design change. OC is iteration-limited at 500. A feasible
trial reduces both final worst-case objectives, so stationarity remains
open. Keep this OC trajectory stopped. Next 4.C.2 generated 3D heat
face fluxes and named overrides. The region deployment succeeded.

**December 22 checkpoint — 4.A.7 and 4.B imported bracket roles.**
[Report and reproduction](benchmarks/l-bracket-design-regions.md).
Independent role and material tables now propagate through the compact
MMA variables, Hᵀ derivatives, physical volume offset, restart, nested
mesh transfer and sharp solve. Unscaled transfer gave 40.0694% volume.
Rescaling toward the lower bounds restores 40%. Independent Q1 and
central differences pass. At 0.5 both solids exceed budget. Densest-cell
selection retains 396/990 and 1,584/3,960 design cells plus the pads.
Two fine cells differ by backend. The separate conservative KS test has
peak 30.96 against 32.72 after 100 updates. Python 472/472, application
checks 2/2 per build, native Serial optimization and stress checks pass.
General unstructured transfer remains open. Next 4.C.1 worst-case
elasticity convergence with OC and MMA. Retain the large solver, QP and
60²×6 time stops. Latest stress archive deployment succeeded.

**December 22 checkpoint — corrected stress optimization archive.**
All 16 2D runs pass independent Q1 and per-update feasibility checks.
Conservative KS keeps sampled stress below 32.71891. The normalized
measure allows peaks up to 35.94. Every run stops at 100 updates.
[Report and fields](benchmarks/l-bracket-filtered-stress.md). The
independent 3D path already used filtered volume sensitivities. Preserve
its 60²×6 timeout. Next finish the 4.A.7 and 4.B imported region tests.

**December 22 checkpoint — 4.A.5 piecewise imported body forces.**
The 5 × 3 and 2 × 2 fixtures match independent Q1 compliance within
1.64e−12 on both builds. Direct CLI checks reject misaligned, incomplete
and out-of-bounds grids. Python 469/469, application checks 2/2 per
build, standalone Serial Gmsh optimization and replay 2/2. See the
[body-force report](benchmarks/elasticity-sampled-body-force.md#imported-l-bracket).
4.A.6 reusable components already pass. Complete the corrected stress
archive, then map 4.A.7 roles and 4.B material IDs on the imported
L-bracket. Keep the prior cost and convergence stops.

**December 22 checkpoint — 4.A.4 sharp operators and refinement.**
[Report, fields, commands and independent audit](benchmarks/l-bracket-fixed-radius.md).
Corrected the Gmsh MMA volume derivative to Hᵀ times cell area and wired
the change tolerance through both CLIs. Earlier optimization histories
are historical. Archived masks remain valid for fixed-field comparisons.
All six 0.036 m filter runs reached 0.01 change at 40% volume. Serial
stopped at 77, 159 and 448 updates, CUDA at 77, 159 and 474. Two finest
mask entries differ. Every threshold solid exceeds budget. The notch
peak rises from 17.09 to 31.74 MPa. Direct and portable CG/Jacobi sharp
replay agree within 1.7e−11 relative on full, historical, corrected and
regional controls. Python passed 468 tests, focused Serial CTests 4/4
and CUDA application CTests 2/2. Next archive corrected stress studies
before 4.A.5 imported piecewise body forces. For 80² and 160² conservative
KS use the checked-in restored initial designs. Uniform 80² is infeasible.
Keep existing Stage 2, QP and 60×60×6 time and iteration stops.

**December 22 checkpoint — 4.A.2 generated case checks complete.**
Half-MBB accepts translated rectangles, the centered sink accepts
translated squares, and full MBB keeps its standard 3 × 1 geometry.
The resolved MBB model now records plane stress as used in both solves.
All six combinations pass independent Q1 density and sharp checks, with
identical exported densities and STL bytes on Serial and CUDA. The two
thresholds retain 71/96 and 40/64 cells, exceeding their volume budgets.
[Report and commands](benchmarks/beam-sink-geometry.md). Python passed
468 tests, geometry and canonical smoke checks passed 14/14 Serial and
34/34 in the CUDA build. Both canonical top88 grids passed all six
Serial comparison checks. The 4.A.3 named-group references are already
verified. Next qualify 4.A.4 portable sharp-solid reanalysis of the
imported L-bracket, followed by fixed-radius refinement at 0.036 m.
Retain the documented Stage 2 convergence and resource stops.

**December 21 checkpoint — 4.A.2 generated 3D heat verified.**
Physical box dimensions now determine the mesh, filter, volume budget,
regularization and sharp heat replay. Normalized sinks, source grids and
response regions move with the box. Use `validate --explain` for physical
bounds and tagged locations before solving. Identical exported densities,
masks and STLs on both backends. The density response scales by 32 and
agrees with independent Q1 within 1.17e−8. The 53.125% solid exceeds 40%.
[Report and commands](benchmarks/generated-box-geometry.md#heat-conduction).
Serial CTest passed 30/30 and the CUDA tree passed 62/62 after correcting
the stale CSV checker to verify the regularization schedule. Python passed
467 tests with optional CAD and mesh dependencies. Next finish 4.A.2
with translated half-MBB and square centered-sink controls, followed by
the remaining imported FE checks. Preserve all Stage 2 stop conditions.

**December 21 checkpoint — 4.A.1 generated cantilever box verified.**
Physical origins and extents now pass through optimization, VTU, in-memory
realization and sharp replay. The anisotropic, translated, origin and
double-length checks pass on Serial and CUDA with identical density
exports, masks and STL bytes. Independent Q1 relative compliance errors
stay below 2.2e−8. Thresholding retains 111/128 cells and exceeds 40%.
[Report and commands](benchmarks/generated-box-geometry.md). Serial
geometry CTest passed 5/5 and the CUDA tree passed 2/2 box tests.
Python discovery passed 465 tests. Next run 4.A.2 heat on the same
geometry, then check the half-MBB and centered-sink rules. Keep the
documented Stage 2 convergence and cost stops in force.

**December 21 checkpoint — 3.B.1 independent control audit.** Exposed
face protection and intermediate manifold checks are active. Four separate
controls give a common verified tagged solid. CAD self-interference,
round-trip geometry and P1 equilibrium pass. Discovery with all optional
meshing and CAD packages ran 464 tests with no skips. See the
[report and commands](benchmarks/voxel-geometry-controls.md) and
[archive](docs/assets/data/voxel-control-audit-20261221/).
The independent 3.A and 3.B checklist examples now have measured results.
The broad Stage 2 gate remains open at the documented solver and
convergence limits. Keep those runs stopped. Next implement 4.A.1
generated 3D cantilever geometry, including filters, normal and in-memory
export and sharp-solid replay. Follow with 4.A.2 heat and canonical cases.

**December 21 checkpoint — 3.B.2 tagged STEP.** Both 204-cell brackets
pass single-solid topology, self-interference and volume checks before
and after conversion. The reopened STEP files retain 32 TopSupport and
four InnerLoad faces at the correct locations and areas. All four CAD
tests pass, including rejection without overwriting the STL. See the
[report and commands](benchmarks/cad-step-adapter.md) and
[archive](docs/assets/data/bracket-step-20261221/). Next verify each
3.B.1 voxel operation independently, including intermediate geometry,
attachment surfaces, dimensional changes and self-interference.

**December 21 checkpoint — 3.B.4 finite heat patches.** The 12³ and
40³ solids pass independent grid and two-level P1 checks for finite
sink area, clipped source area, heat balance and residuals. The finer
P1 responses differ from Q1 by 1.20% and 4.09%. All 461 Python tests
passed with OCP, TetGen and MeshPy. See the [report and commands](benchmarks/large-heat-realization.md)
and [archive](docs/assets/data/finite-heat-20261221/). The prior 40³
remesh cap remains binding. Next check 3.B.2 CAD tag recovery for the
trimmed bracket and 3.B.1 per-operation geometry validation.

**December 21 checkpoint — 3.B.3 subcell response.** Clipped P1 traction
integration preserves the patch area, resultant and moment on both
cantilever STLs. Both independent mesh pairs pass equilibrium. Subcell
compliance goes from 0.51% higher to 0.79% lower. Default boundary
refinement exceeded the generated-element cap. The archived runs preserve
facets with 7,000 added points at most. Very small elements remain a
limitation. See the [report and commands](benchmarks/subcell-surface.md)
and [archive](docs/assets/data/subcell-analysis-20261221/). Three focused
tests pass. Next verify 3.B.4 finite source and sink tags on the 12³
and 40³ heat solids. Keep the existing mesh caps and stopped runs.

**December 21 checkpoint — 2.C.3 projection choices and 3.B.1 cleanup.**
All 12 large-grid field choices and 60 linear solves pass. Histories
match except for grayness. See the [commands](benchmarks/projection-output-fields.md)
and [archive](docs/assets/data/c3-projection-fields-20261221/).
Convergence budgets remain stopped. In the independent 3D bracket
study both column-removal policies preserve attachments, one through-hole
and 39.84% volume. Ranking by element work limits the compliance increase
to 4.31% on the coarse grid, but stress still fails on all three levels.
See the [report and commands](benchmarks/l-bracket-3d-case-realization.md)
and [archive](docs/assets/data/bracket-trim-20261221/). Discovery with
MeshPy and TetGen ran 460 tests with three skips. Next tackle physical
patch integration for 3.B.3 subcell reanalysis, then 3.B.4 finite heat
source transfer. The original 60,000 estimated and 100,000 generated
tetrahedron caps still apply. Keep the stopped 2.C.3 stacks, 60×60×6
bracket optimization and 6.B.4 solve stopped.

**December 21 checkpoint — 3.B.3 planar bracket.** The largest in-budget
mask from the normalized 40×40 design fails its stress bound on all four
Q1 and P1 refinements. The finest compliance difference is 0.82%, while
stress continues to rise. Both paths pass equilibrium. P1 also checks
moments and integrates the regional KS by triangle area. See the
[report and commands](benchmarks/remeshed-elasticity.md) and
[archive](docs/assets/data/bracket-planar-20261221/). Python discovery
ran 458 tests with three optional skips using MeshPy and TetGen.
The large projection checks are archived above.

**December 21 checkpoint — 2.C.3 fixed-weight recheck complete.**
All 21 corrected 512×256 elasticity probes pass. The 75 solves have
maximum recomputed relative residual 4.74e-9 or lower. All 45 penalty
pairs and 18 fixed-schedule pairs are covered. See the [report and commands](benchmarks/c3-regularization-continuation.md)
and [archive](docs/assets/data/c3-fixed-elasticity-recheck-20261221/).
All 12 normal-output follow-ups passed. Preserve the existing stops.

**December 21 checkpoint — 3.A.1 and 3.A.2 robust output selection.**
Generated cases accept `outputs.projection_field`. Serial and CUDA pass
all three field selections for both physics and dimensions. Saved and
in-memory geometry matches byte for byte. Replay rejects a conflicting
summary. See the [report, inputs and commands](benchmarks/projection-output-fields.md)
and [archive](docs/assets/data/projection-output-fields-20261221/).
Both fixed-weight and large-grid follow-ups are archived above.

**December 21 checkpoint — 3D L-bracket independent remeshing.**
The inner-notch load face and top support now survive three tetrahedral
remeshes, with per-cell area, force and moment checks. On the same solid,
three Q1 subdivisions and three P1 meshes still differ in compliance by
11.58% at their finest levels. The next levels exceed existing caps.
See the [report and command](benchmarks/l-bracket-3d-case-realization.md)
and [archive](docs/assets/data/bracket-tet-refinement-20261221/).
The Python suite with TetGen ran 457 tests with six optional skips.

**Active 2.C.3 checkpoint, December 21 — 164/164 scientific pairs.**
The [coverage inventory](docs/assets/data/c3-weight-pairs-20261221/coverage.json)
now includes all applicable weight schedules for both physics in both
dimensions. All 24 additional runs and 88 recorded solves pass weight,
residual and volume checks. See the [report and commands](benchmarks/c3-regularization-continuation.md).
The affected fixed-regularization and new robust output choices now pass. Do not extend any stopped convergence budget. The 2D
default and high-cost stacks remain iteration-limited and the large
3D high-cost elasticity run remains time-limited.

**December 21 checkpoint — 3.A.4 surfaces.** Marching tetrahedra and
whole voxels both pass STL closure, orientation, topology and physical patch
checks on the thin-neck fixture and archived 24×12×12 beam. The subcell
beam has 0.47% less volume and 12.57% less area. The Python suite ran 456
tests with seven skips. See the [report and commands](benchmarks/subcell-surface.md)
and [archive](docs/assets/data/subcell-surface-20261221/).
Independent remeshing on the inner-notch load and subcell responses remain
open. The large-grid and CUDA checks below are still running.

**December 21 checkpoint — 3.A.3 fixture.** The [subcell contract](benchmarks/subcell-surface.md)
freezes the interpolation, tie, box closure and attachment rules. The
voxel reference passes the 174-cell, volume 0.087, single-component and
Euler characteristic zero checks. The next independent geometry task is
3.A.4, marching tetrahedra on this fixture and the archived 24×12×12
prismatic cantilever. The 2.C.3 schedule and 3.A.1 backend verification
are in progress.

**Active 2.C.3 checkpoint, December 21 — regularization schedules.**
All four large grids pass the four-update phase-field schedule and residual
and volume checks. Coverage now distinguishes fixed and continued weights,
with 164 applicable pairs per grid. The Python suite ran 450 tests with
seven skips. See the [report and commands](benchmarks/c3-regularization-continuation.md)
and [archive](docs/assets/data/c3-continued-phase-field-20261221/).
The 24 subsequent probes completed and are archived below.

**December 21 checkpoint — bracket threshold limits.** The exact search
over 14 saved fields rules out simultaneous connectivity and 40% volume
for all six 3D fields. Five 2D fields yield valid in-budget solids. The
largest valid mask from each fails its regional stress bound, with native
and independent compliance and peak agreement within 6.6e-10. The Python
suite ran 448 tests with seven skips. See the [report and command](benchmarks/l-bracket-threshold-limits.md)
and [archive](docs/assets/data/bracket-threshold-limits-20261221/). Further
3D progress requires a different design or a change to mask construction.
Do not rerun the timed-out 60×60×6 optimization.

**December 21 checkpoint — 3D case realization.** The bracket runner now
exports the connected anchored mask and STL, then checks full-material Q1
equilibrium, signed stress responses and volume. Serial and CUDA produce
identical solids at 0.35. The 20-update density designs meet their bounds,
but the solid fails both volume and stress. See the [report and commands](benchmarks/l-bracket-3d-case-realization.md)
and [archive](docs/assets/data/bracket-realization-3d-20261221/). The Python
suite ran 445 tests with seven skips. Next check whether any uniform threshold
can preserve the attachments within budget for the 2D and 3D designs.

**December 21 checkpoint — bridge solid stress.** All 16 threshold and
grid combinations pass surface and equilibrium checks. Sampled von Mises
peaks increase on both refined designs at threshold 0.5. See the
[report and commands](benchmarks/bridge-topology-reference.md) and
[archive](docs/assets/data/bridge-reference-20261216/). The Python suite
ran 442 tests with seven skips. Fixed-geometry convergence remains open.

**December 21 checkpoint — bridge solid reanalysis.** The 2D bridge
threshold sweep now checks boundary loops and independent plane-strain
equilibrium on both grids. At threshold 0.5 compliance rises from 31.14
to 47.71 under refinement. Solid quality and source matching remain open.
See the [bridge report](benchmarks/bridge-topology-reference.md).

**December 21 checkpoint — 3D bracket volume bounds.** The bounded 3D
stress pilot now accepts physical and fraction bounds on the 0.128-volume
notched domain. Serial and CUDA pass independent volume integration and Q1
stress/compliance reanalysis. See the [report](benchmarks/volume-bounds.md).
The two-update pilots remain iteration-limited.

**December 21 checkpoint — structured Gmsh volume.** The 2D L-bracket
and structured Gmsh heat cases now accept physical and fraction bounds.
Active-cell integration, role measures, refinement and missing-cell accounting
pass on Serial and CUDA. See the [volume report](benchmarks/volume-bounds.md).
General imported domains and the 3D bracket pilot remain open.

**December 21 checkpoint — 3D point constraints.** Generated cantilevers
now support displacement projection and magnitude bounds with compliance
MMA. Independent Serial/CUDA Q1 reanalysis checks the bounded pilots.
Tighter bounds can fail the move or dual gates. See the
[report](benchmarks/displacement-constraints-3d.md).

**December 21 checkpoint — 3D point objectives.** Generated cantilevers
now support displacement projection and magnitude objectives. Independent
Serial/CUDA Q1 reanalysis and native directional gradient checks pass.
See the [report](benchmarks/displacement-objectives-3d.md). Broader load combinations remain open.

**December 21 checkpoint — displacement magnitude objective.** A 2D
cantilever minimizes point displacement magnitude with MMA. Independent
Serial/CUDA Q1 reanalysis agrees within 9.8e-9 relative error after five
updates. See the [report](benchmarks/displacement-magnitude-objective.md).
Broader response combinations remain open.

**December 21 checkpoint — physical volume.** Generated 2D/3D cases
accept physical-volume and fraction upper bounds and report their residuals.
Independent VTU integration agrees within 8.4e-9 on Serial and CUDA.
See the [report](benchmarks/volume-bounds.md). Regional design and total-material budgets now pass
independent fixed-role checks. Structured Gmsh bounds now pass. General imported domains remain open.

**December 21 checkpoint — heat KS objectives.** Generated 2D and 3D
heat cases now minimize named-region KS maximum temperature with MMA.
Independent Q1 responses and directional derivatives pass on Serial and CUDA.
See the [report](benchmarks/heat-ks-temperature-objective.md). Broader
load, region and optimizer combinations remain open.

**December 21 checkpoint — 2D stress objectives.** Imported plane-stress
L-bracket pilots now support von Mises and maximum-principal minimization
and minimum-principal maximization. Normalized constrained MMA and feasible
descent pass independent Serial/CUDA reanalysis. See the
[combined report](benchmarks/l-bracket-stress-objectives.md).
Broader response catalog coverage remains open.

**December 21 checkpoint — stress objectives.** The 3D bracket now
supports von Mises and maximum-principal minimization and minimum-principal
maximization with a volume bound. Two-update Serial/CUDA pilots pass independent
Q1 reanalysis. See the [report](benchmarks/l-bracket-stress-objectives.md).
The 2D objective path and broader catalog remain open.

**December 21 checkpoint — 2D principal-stress constraints.** Imported
plane-stress L-bracket pilots now support maximum-principal upper and
minimum-principal lower bounds. Native directional checks and independent
Serial/CUDA final reanalysis pass. Sampled extremes exceed the normalized
bounds. See the [2D report](benchmarks/l-bracket-principal-2d.md).
Response objectives and broader catalog coverage remain open.

**December 21 checkpoint — principal-stress optimization.** The bounded
3D true-notch bracket supports maximum-principal upper and minimum-principal
lower KS constraints. Two-update Serial/CUDA pilots pass independent Q1
reanalysis and directional checks. Normalized KS does not bound sampled
extremes. See the [report](benchmarks/l-bracket-principal-optimization.md).
Broader catalog coverage remains open.

**December 21 checkpoint — bracket principal stress.** Independent
2D and 3D fixed-solid Q1 reanalyses now report signed principal stress
extrema. Both extrema grow in magnitude across the refinement ladder.
See the [report](benchmarks/l-bracket-principal-stress.md). Native
principal-stress constraints and objectives remain open.

**December 21 checkpoint — displacement magnitude.** A 2D point-norm
constraint passes independent Q1 responses and native directional checks
on both backends. See the [report](benchmarks/displacement-magnitude.md).
The zero-displacement convention is a zero subgradient.

**December 21 checkpoint — iterative displacement responses.** Portable
Q1 state and adjoint solves and assembled Q2 CG pass independent response
checks on both backends. Q2 reference directional differences pass. See the
[report](benchmarks/displacement-iterative.md). Other operators and bounds
remain open.

**December 21 checkpoint — displacement objective.** A bounded generated
2D cantilever minimizes signed projected displacement with MMA. Independent
Q1 responses pass on both backends. See the
[report](benchmarks/displacement-objective.md). Higher-order and iterative
operators and broader combinations remain open.

**December 21 checkpoint — named heat fluxes.** Generated 2D assembled
heat loads support independent full-face fluxes and sink patches. Q1
reference responses and heat balance pass on both backends. See the
[report](benchmarks/heat-case-boundary-flux.md). Other boundary types remain open.

**December 21 checkpoint — generated heat flux.** Full-face prescribed
flux on three non-sink faces is supported for 2D assembled NAND thermal
compliance. Independent Q1 and analytical checks pass on Serial and CUDA.
See the [report](benchmarks/heat-boundary-flux.md). Other boundary types
and per-load overrides remain open.

**December 21 checkpoint — sampled elasticity force.** Generated 2D/3D
assembled cantilevers now accept aligned global Cartesian body-force grids.
Independent Q1 integration and first OC updates pass on both backends.
See the [report](benchmarks/elasticity-sampled-body-force.md).
The imported true-notch L-bracket also passes a bilinear force check.
Other imported meshes and piecewise grids remain open.

**December 21 checkpoint — reusable components.** A constrained elasticity
template and explicit case resolve identically, including capability reports.
See the [component report](benchmarks/case-components.md).

**December 21 checkpoint — regularization schedule.** Corrected the 2D
elasticity regularization gradient chain. Independent two-update checks
pass with and without projection on both backends. Matched solid screens
remain unconverged at 20 updates. See the
[report](benchmarks/elasticity-regularization-gradient.md).

**December 21 checkpoint — regional projection.** Generated 2D elasticity
roles now support robust projection with OC and MMA. Independent gradient
and first OC update checks pass on Serial and CUDA. See the
[report](benchmarks/elasticity-regional-projection.md). Regularization and
other regional combinations remain open.

**December 21 checkpoint — trust-region reference.** SLSQP and
trust-constr pass bounded 2D cantilever stationarity and volume checks.
The exact reduced Hessian passes directional differences. See the
[report](benchmarks/trust-region-cantilever.md). The case runner exposes a bounded Serial reference adapter. Native integration remains open.

**December 21 checkpoint — weighted response constraints.** A two-load
2D cantilever applies weighted displacement and per-load KS stress bounds.
Independent responses and backend histories pass. See the
[report](benchmarks/elasticity-weighted-constraints.md).

**December 21 checkpoint — combined response bounds.** A 2D MMA
cantilever checks displacement and KS stress constraints together.
Independent final responses pass on Serial and CUDA. Strict trajectory
parity fails and is recorded in the [report](benchmarks/elasticity-multiple-constraints.md).

**December 21 checkpoint — bracket regional stress.** Fixed-region RMS
stress changes by 0.408% in 2D and 0.547% in 3D on the last refinement
step. Sampled peaks continue to grow. See the
[report](benchmarks/l-bracket-region-stress.md).

**December 21 checkpoint — regional volume reports.** Successful regional
runs now archive design material, fixed-solid, keep-out and total volumes.
2D and 3D Serial/CUDA outputs agree. See the [report](benchmarks/regional-volumes.md).

**December 21 checkpoint — regional elasticity derivatives.** Independent
Q1 objective and volume differences and first OC updates verify the 2D
role-map transpose and fixed-volume offset on Serial and CUDA. See the
[report](benchmarks/elasticity-region-gradients.md). Projection and
regularization remain outside this check.

**December 21 checkpoint — worst-case elasticity.** A bounded 2D cantilever
selects the maximum compliance and its active gradient. Independent Q1
solves and first OC updates pass on Serial and CUDA, including duplicate
loads and a weighted control. See the [report](benchmarks/worst-case-elasticity-2d.md).
Nonsmooth convergence and broader combinations remain open.

**December 21 checkpoint — frozen bridge slab.** Independent Q1 checks
now compare a native 3D bridge design on coarse and uniformly refined
analysis meshes. Load, force and moment balance pass. Compliance changes
by 11.0%, leaving convergence open. See the [report](benchmarks/bridge-frozen-3d.md).

**December 21 checkpoint — fixed regional 2D solid refinement.** The same
40×40 bracket solid is subdivided twice and three times with material
interfaces preserved. Compliance approaches a limit, while sampled peaks
continue to grow near the notch. See the [report](benchmarks/l-bracket-regional-solid-refinement.md).

**December 21 checkpoint — fixed 3D solid refinement.** A single thresholded
20×20×2 bracket solid is independently reanalyzed at 1×, 2× and 3× voxel
subdivision. Equilibrium passes, while sampled peaks grow near the notch.
The [report](benchmarks/l-bracket-solid-refinement.md) records the fixed
geometry, resource use and stress limitations. The capped native 60-grid
optimization remains stopped.

**December 21 checkpoint — regional bracket realization.** The 40×40
imported bracket preserves named elastic properties through thresholding
and sharp Q1 reanalysis. Serial and CUDA pass independent compliance and
sampled stress checks within 1.5e−11 relative. A 20×20 candidate was
rejected for a point contact. See the [report](benchmarks/gmsh-bracket-solid-materials.md).
3D imported material realization and peak-stress convergence remain open.

**December 21 checkpoint — imported bracket materials.** The true-notch
2D Gmsh bracket accepts named physical groups with separate Young’s moduli
and Poisson ratios. Assembled and portable Q1 stiffness, compliance and
sampled stress sensitivities use the same regional properties. Independent
checks and limits are recorded in the
[report](benchmarks/gmsh-bracket-materials.md). The subsequent checkpoint covers 2D regional realization.
3D imported bracket materials remain open.

**December 21 checkpoint — imported heat materials.** Structured 2D Gmsh
heat cases now assign named conductivities to design and fixed-solid groups.
Independent Q1 checks cover two refinement levels, OC and MMA, and assembled
and portable operators on Serial and CUDA. See the
[report](benchmarks/gmsh-heat-materials.md). Imported realization, elasticity
materials and general unstructured meshes remain open.

**December 21 checkpoint — regularization comparison.** A 36-case
fixed-weight and linear-schedule screen completes on Serial and CUDA.
All runs reach the 20-update cap with high gray fractions. The
[comparison](benchmarks/regularization-sweep.md) records responses and
design changes. Larger and converged comparisons remain open.

**December 21 checkpoint — regularization continuation.** Heat and elasticity
in 2D and 3D now support linear weight schedules for gradient, double-well
and phase-field penalties. Histories record the applied weight. A
[verification script](benchmarks/regularization-continuation.md) checks
the objective difference against density-based penalty calculations and
checks the final-weight clamp.

**December 21 checkpoint — portable regional elasticity.** The Q1 portable
operator now uses cellwise constitutive coefficients for generated 2D and 3D
elasticity. The state, Jacobi diagonal and energy kernels share the same
coefficients. See the [portable report](benchmarks/portable-variable-poisson.md)
for assembled controls and independent Q1 checks. The CPU matrix-free
operator and regional stress constraints remain outside this path.

**December 21 checkpoint — A/B pilot case runner.** The bounded 2D Q1
independent-supports pilot is now available through `topd2 validate` and
`topd2 run`. It writes the resolved input, response/design report and
iteration history. CLI tests and independent response checks pass. The
pilot remains serial and limited to 128 cells; general native integration
and scale qualification remain open. See the
[report](benchmarks/elasticity-ab-supports.md).

**December 21 checkpoint — 3D variable Poisson ratios.** Generated assembled
3D elasticity now supports distinct regional Poisson ratios with OC and MMA.
Independent Q1 density and solid checks cover the new constitutive mapping.
See the [report](benchmarks/variable-poisson-3d.md). The subsequent
checkpoint covers portable operators. Imported materials and regional
stress responses remain open.

**December 21 checkpoint — variable Poisson ratios.** Generated 2D
plane-strain elasticity now supports distinct regional Poisson ratios with
assembled OC, MMA and GCMMA. Independent final-density and solid Q1 checks
pass. See the [report](benchmarks/variable-poisson-2d.md). The subsequent
checkpoint covers 3D assembled operators and the latest covers portable
operators. Imported materials and stress responses remain open.

**December 20 checkpoint — independent A/B supports.** A standalone 8×4
plane-strain Q1 pilot now solves the A/B example with separate supports,
regional stress and point displacement limits. Both limits are active and
pass independent final response checks. Directional, isolated, reordered and
changed-support tests pass. See the [report](benchmarks/elasticity-ab-supports.md).
The subsequent checkpoint adds a bounded case-runner adapter. General
native integration and scale qualification remain open.

**December 20 checkpoint — planar regional solid reanalysis.** Generated 2D
heat and plane-strain elasticity now carry named properties through planar
realization and independent Q1 reanalysis. Serial and CUDA pass uniform
native controls, scaling and fixed-role conflict checks. See the
[report](benchmarks/regional-solid-2d.md). Imported meshes, multiple loads
and variable Poisson ratios remain open.

**December 20 checkpoint — regional solid reanalysis.** Generated 3D heat
and elasticity preserve named material assignments through voxel realization
and independent Q1 reanalysis. Both backends pass uniform native controls,
material scaling and fixed-role conflict checks. The path is bounded to
32,768 cells, one uniform load and shared elastic Poisson ratio. See the
[report](benchmarks/regional-solid-3d.md). The planar checkpoint covers 2D.
Imported meshes and variable Poisson ratios remain open.

**December 20 checkpoint — named 3D materials.** Generated 3D heat and
elasticity regions now support named properties with OC and MMA. The
[verification report](benchmarks/named-materials-3d.md) records independent
Q1 comparisons. The subsequent regional solid checkpoint covers bounded
3D realization. Variable Poisson ratios and imported meshes remain open.

**December 20 checkpoint — named elastic materials.** Generated 2D
cantilever regions now support named Young’s moduli with a shared Poisson
ratio. Serial and CUDA pass uniform controls, portable comparisons and
independent heterogeneous Q1 reanalysis. See
[the report](benchmarks/named-elasticity-materials.md). Later checkpoints
cover 3D and bounded regional realization. Variable Poisson ratios and
imported meshes remain open.

**December 20 checkpoint — named thermal materials.** Generated 2D heat
regions can assign named conductivities to design and fixed-solid cells.
OC, MMA and GCMMA controls and native gradient checks pass on Serial and CUDA.
Independent Q1 reanalysis agrees within 1.17e−8 relative compliance. See
[the report](benchmarks/named-heat-materials.md). Imported, 3D, elastic and
material-aware realization paths remain open.

**December 20 checkpoint — portable elasticity energy.** The 2D compliance
path computes unit energies on the execution space. Nonunit-modulus checks
and 12 switch stacks pass on Serial and CUDA. Fresh 512×256 pilots agree to
7.65e−13 relative compliance. Serial takes 296.36 s, exceeding the 180 s
pilot gate, so the full pair is skipped. Generated 2D elasticity now rejects
unsupported plane stress during validation. See the
[scale report](benchmarks/production-portable-elasticity-scale.md) and
[archive](docs/assets/data/portable-elasticity-energy-20261220/).


**December 20 checkpoint — stress norms.** Independent solid reanalysis
now reports volume-weighted RMS and p=4 von Mises norms. The 2D RMS changes
more slowly under refinement than the peak, though both norms still change.
These are postprocessing diagnostics. See [the report](benchmarks/solid-stress-norms.md).

**December 20 checkpoint — independent tetrahedral reanalysis.** TetGen
meshes the validated 3D voxel surfaces for separate P1 heat and elasticity
solves. The finest heat and elastic compliances differ from grid-solid results
by 1.28% and 0.49%. Balance checks pass. Peak elastic stress rises with
refinement and remains unqualified. See [the report](benchmarks/remeshed-volume.md).

**December 20 checkpoint — independent elasticity remeshing.** A separate
P1 plane-stress analysis uses constrained triangular meshes and the original
named Gmsh support and load segments. Four levels pass force balance and
residual checks. The finest compliance is 9.16% above the grid-solid value.
Peak element stress rises with refinement, so stress qualification remains
open. See [the report](benchmarks/remeshed-elasticity.md).

**December 20 checkpoint — independent heat remeshing.** A MeshPy
constrained triangulation and separate P1 heat assembly reanalyze the 80×80
realized heat profile at four mesh levels. Area and heat balance pass. The
finest compliance differs by 1.71% from the grid-solid result. See
[the report](benchmarks/remeshed-heat.md). The adapter currently supports
left-side sinks and uniform sources. Elasticity and broader boundary tags
remain open.

**December 20 checkpoint — voxel geometry controls.** The standalone 3D
tool now offers explicit majority smoothing, component removal, enclosed
hole filling and a discrete minimum-feature screen. Each operation reports
volume, area and changed volume, and the final surface is manifold-checked.
Five focused tests pass. See [the report](benchmarks/voxel-geometry-controls.md).
Attachment protection is supplied explicitly and changed solids require
independent reanalysis.

**December 20 checkpoint — single-solid CAD adapter.** The optional OCP
adapter sews validated ASCII STL triangles into a faceted STEP solid and
checks topology, self-interference, volume and STEP read-back. The input mesh
is retained on failure. A 44-triangle heat realization and an L-shaped test
pass. Multiple shells and large surfaces remain outside the adapter's scope.
See [the adapter report](benchmarks/cad-step-adapter.md).

**December 20 checkpoint — production transfer profiling.** Optional Kokkos
regions and a loadable tool measure explicit CUDA copies and host-region
time in the production portable operators. Compliance-only heat optimization
now retains its state on the execution space. Solve-region D2H copies fell
from 19,992 B (2D) and 7,560 B (3D) to zero in the two-update pilots. Response
cases and backend parity pass. Stress/temperature responses still copy state,
and heat and 3D elasticity rebuild setup per evaluation. See
[the profile report](benchmarks/portable-production-profile.md).

**December 20 checkpoint — portable heat integration.** The
`matrix_free_portable` option now connects 2D imported and 3D generated Q1
heat to the portable operator with CG or CG-Jacobi and homogeneous Dirichlet
data. Serial and CUDA assembled-reference checks cover nonuniform
conductivity, energy and temperature adjoints. Two-update case runs pass
with maximum design differences of 1.33e−14 in 2D and 1.61e−15 in 3D.
See [the report](benchmarks/portable-heat-q1.md) and
[the evidence](docs/assets/data/portable-heat-q1-20261220/).
State transfers, response assembly, adjoint contractions and boundary flux
evaluation still use host data. Stage 5 remains open for broader options,
transfer profiling and scale qualification.

**December 20 checkpoint — 3D portable bracket integration.** The Q1
portable elasticity operator now supports 3D and the true-notch stress pilot
can select matrix-free CG-Jacobi. The assembled path remains available for
comparison. Serial and CUDA operator checks and two-update case runs pass.
The maximum density difference is 1.03e−13. See
[the 3D report](benchmarks/portable-bracket-3d.md) and
[the evidence](docs/assets/data/portable-bracket-3d-20261220/).

**December 20 checkpoint — imported elasticity portable operator.** The
2D Q1 Gmsh L-bracket now accepts `matrix_free` with CG or CG-Jacobi.
The state and stress-adjoint solves use deal.II Portable::MatrixFree.
Compliance energy is evaluated on the execution space, and compliance-only
solves retain the state there. Stress sampling and its direct and adjoint
contractions still use host data. Serial and CUDA operator tests and two-update case runs pass. Maximum
case density difference is 2.84e−13 and the maximum residual is 9.95e−11.
See [the report](benchmarks/portable-gmsh-elasticity.md) and
[the evidence](docs/assets/data/portable-gmsh-elasticity-20261220/).
Keep Stage 5 open for heat integration, broader option coverage, transfer
profiling and scale qualification.

**December 20 checkpoint.** High-cost elasticity pilots passed in both dimensions. Serial took 568.64 s and 183.47 s, exceeding the 180 s full-run eligibility threshold. Both full pairs were skipped. See [scale results](benchmarks/portable-scale-results.md). Stage 5 production device residency and the full release gates remain open.

**December 20 checkpoint.** All 16 benchmark manifests validate and the archived suite audit passes with the optimized hotspot directory. The high-cost 2D heat pair passed and is published. Default elasticity pilots passed in both dimensions, but Serial projected beyond 3600 s. Both full pairs were skipped. See [scale results](benchmarks/portable-scale-results.md). High-cost elasticity pilots remain to be evaluated. Stage 5 production device residency and the full release gates remain open.

**December 16 checkpoint: cellwise conformal elasticity reanalysis.** The
`conformal_plate_cellwise_compliance` path triangulates the sampled cut cells
directly via `Geometry/ConformalCutTriangulation2D.hpp`, refines globally to
levels 0/1/2, and solves the same P1 plate problem. Measured cut_gap values
are 3.38e-4 (level 0), 5.84e-3 (level 1) and 7.48e-3 (level 2), all below the
2% gate, with compliance decreasing at every level. See
[results](benchmarks/elasticity-interface-evolution.md) and
[run logs](docs/assets/data/elasticity-interface-cellwise-20261216/).

**December 16 checkpoint: conformal holes and heat evolution.** Cellwise
triangulation now supports holes and disconnected regions. Seeded annulus
heat and elasticity checks pass at 65, 129 and 257 nodes. Three heat steps
reduce compliance from 2.04212 to 1.98177 with a final conformal gap of
1.37%. Five focused CTests pass. See [results](benchmarks/implicit-holes-conformal.md).
The high-cost 2D heat pair passed with maximum objective gap 1.53e−12. See [scale results](benchmarks/portable-scale-results.md). Native Serial and
CUDA app builds and both MMA constraint checks passed.

**December 16 checkpoint: MMA dual residency.** Revision `943da0f` passes
small Serial/CUDA robust checks for both physics and dimensions with zero
explicit CUDA iteration copies. See [profile](benchmarks/portable-heat-elasticity-q1.md).
The ellipse analytic gate PASSED (see docs/assets/data/implicit-holes-conformal-20261216/ellipse-shape-257.log: relative_gap 1.60e-4 and 1.38e-4 at 257 nodes, flux_exact_gap 2.58e-5 and 6.36e-5). The high-cost 2D heat suite status is unknown and it is not currently running.

**December 16 checkpoint: matched 3D bracket budgets.** The 20²×2 and
40²×4 40-update designs pass sampled bounds; restricted mean density
difference is 0.01032, with 95.703% threshold agreement. See the
[stress report](benchmarks/l-bracket-optimized-peaks.md). Both runs hit
the update limit.

**December 16 checkpoint: high-cost heat scale.** The 40³ Serial/CUDA
20-update pair passed with 1.45e−12 maximum objective gap and valid robust
fields. See [scale results](benchmarks/portable-scale-results.md). The 2D
full pair is running in session 89644 using frozen revision 92f9634. A
change to remove MMA dual transfers is building in session 85844; verify
small parity and transfer profiles before using it for new pilots.

**December 16 checkpoint: native bracket parity and ellipse shape screen.**
The 80² Gmsh bracket passes on CUDA design kernels with maximum compliance
gap 2.72e−7 and density gap 1.05e−6; independent peak is 31.07743. Both
focused Gmsh CTests pass. The ellipse heat flux screen agrees with centered
differences to 1.60e−4 at 257 nodes. See [bracket report](benchmarks/l-bracket-optimized-peaks.md)
and [shape report](benchmarks/implicit-heat-pde-shape-derivative.md).
Portable high-cost 3D heat is running in session 78240; the 2D heat pilot
pair and 2D elasticity split pilot are being evaluated.

**December 16 checkpoint: portable switch screen passed.** All 42 small
configurations passed Serial/CUDA reference and parity checks, covering all
pairs of the four Stage 2 scientific axes. See [screen report](benchmarks/portable-switch-coverage.md)
and [records](docs/assets/data/portable-switch-screen-20261216/). This does
not qualify the production case path. The CUDA application build is no longer running (session 42267 has ended). Next: check the native bracket backend,
then run bounded split-residual and high-cost scale pilots.

**December 16 checkpoint: 160² bracket passed.** The 100-update
160² run passes independent sampled stress audit with peak 30.64553 against
32.71891. Restricted 80²/160² density difference is 0.01271 mean absolute,
with 98.706% threshold agreement. See [bracket report](benchmarks/l-bracket-optimized-peaks.md).
The portable switch screen passed; see the latest checkpoint.

**December 16 checkpoint: stress restoration.** Revision `b7a16cb` adds raw
Gmsh design export and projected stress descent for feasible seeds. The 80²
100-update bracket passes the independent sampled audit; its density differs
from 40² by 0.01755 mean absolute after restriction. Both 80² and 160² seeds
pass restoration in one step. See [bracket report](benchmarks/l-bracket-optimized-peaks.md).
The 160² optimization passed as recorded above. At `7f6d7dd` the CUDA 2D elasticity
pilot passed but Serial failed its true residual gate; see [pilot evidence](docs/assets/data/portable-scale-elasticity2d-refinement-20261216/).
The split correction is built; its bounded pilots remain to run.

**December 16 checkpoint: portable sensitivity and transfer profile.**
Revision `7f6d7dd` passes small Serial/CUDA reference and parity checks in
both physics and dimensions. Explicit Kokkos field copies in CUDA iteration
phases are zero; setup/reference/output copies are recorded separately.
See [profile evidence](docs/assets/data/portable-sensitivity-profile-20261216/)
and [limits](benchmarks/portable-heat-elasticity-q1.md). The separate residual
correction path awaits the large elasticity pilot.

**December 16 checkpoint: conservative bracket refinement.** The 2D 40²
100-update and 3D 40²×4 40-update fields pass independent sampled stress
audits. The 3D 100-update run hit its 600 s cap at 46 updates. Restricted
3D density agreement is 95.70% at threshold 0.5; unequal budgets prevent a
convergence claim. See [bracket audit](benchmarks/l-bracket-optimized-peaks.md).
Fine 2D uniform starts violate the conservative bound; projected stress
restoration now supplies feasible starts, as recorded above.

**December 16 checkpoint: 2D heat scale passed.** The 512×256
Serial/CUDA 20-update pair passed with 4.04e−12 maximum relative objective
gap. See [scale results](benchmarks/portable-scale-results.md). Runs overlapped
other work. The next checks cover elasticity residual refinement and bracket
mesh transfers; Stage 5 production switching remains open.

**December 16 checkpoint: portable MMA and projection continuation.**
Constrained MMA passes Serial/CUDA identity and robust stack checks in both
dimensions and physics. The [MMA evidence](docs/assets/data/portable-mma-q1-20261216/)
records a maximum centered derivative gap of 5.66e−9 and feasible exported
volumes; the nonlinear correction branch was not triggered. Source revision
`b5285b7` identifies the tested implementation. Projection continuation in
`c52bd8a` now passes OC and MMA Serial/CUDA comparisons; all 16 robust
fields pass ordering and volume checks. The maximum centered derivative gap
is 7.33e−9. See [continuation evidence](docs/assets/data/portable-continuation-q1-20261216/).
Sensitivity filtering and transfer accounting in `d5ce794` passed, as
recorded above. The 2D heat scale run passed; see the checkpoint above. Continue Stage 5 switch and scale qualification.

**Historical checkpoint: Stage 5 projection and scale, December 16.** The
512×256 heat Jacobi pilots on Serial and CUDA completed two states but
failed the declared 1e−10 recomputed-residual gate (3.49e−10 and
3.47e−10). The suite was stopped before any 20-update run or other pilot.
[Failure records](docs/assets/data/portable-scale-residual-failure-20261216/)
preserve binary hashes and resources. The revised solver adds up to three
CG restarts from the current state on a true-residual miss. A two-field
density filter now passes Serial/CUDA small reference and centered
derivative checks in both dimensions; see [filtered evidence](docs/assets/data/portable-filter-q1-20261216/).
The revised heat 2D pilots and 20-update pair pass on Serial and CUDA. It uses
the 600 s pilot and 3,600 s full-run caps. Do not duplicate or replace the
executables in `build/repo-serial/verified-bin` and `build/repo-cuda` while
it runs. New projection builds use separate output directories. Afterward
inspect the records, continue eligible independent scale cases, and publish.
The optional smooth projection uses the existing Heaviside kernel and
transpose filter chain, with nonlinear physical-volume OC bisection.
Serial/CUDA beta 4 and 8 checks pass in both dimensions and physics;
centered compliance and volume derivative gaps are at most 3.14e−9.
See [projection evidence](docs/assets/data/portable-projection-q1-20261216/).
The separate scale suite in session 23259 finished. The 3D heat
20-update pair passed with 1.40e−12 maximum objective gap. The 2D
elasticity Serial pilot was stopped on a 1.20e−10 residual miss; CUDA
passed. Both 3D elasticity pilots passed but the Serial projection
exceeded the 3600 s full-run budget. See
[scale results](benchmarks/portable-scale-results.md) and
[elasticity pilot records](docs/assets/data/portable-scale-elasticity-pilots-20261216/).
Optional gradient, double-well and phase-field
regularization now pass Serial/CUDA reference, volume and centered
derivative checks in both dimensions and physics. The largest derivative
gap is 3.22e−9 and total objective histories match at printed precision.
See [regularization evidence](docs/assets/data/portable-regularization-q1-20261216/).
Build outputs remain in the separate projection directories.
SIMP/RAMP linear and continued material parameters now pass the same
checks with phase-field regularization and projection. The largest
centered derivative gap is 8.18e−9; see
[material evidence](docs/assets/data/portable-material-q1-20261216/).
Robust projection now checks eroded compliance, nominal output and dilated
volume. Two settings pass Serial/CUDA reference and derivative checks,
with a maximum derivative gap of 4.11e−9. All 16 exported fields pass
ordering and volume checks. See
[robust evidence](docs/assets/data/portable-robust-q1-20261216/).
The [L-bracket peak audit](benchmarks/l-bracket-optimized-peaks.md) now
checks saved optimized fields independently. Normalized KS permits sampled
peaks up to 7.38% above the bound. New 2D and 3D conservative cases pass
sampled peak bounds at 100 updates; convergence and continuous peak
qualification remain open.
The production switch matrix remains open.

**December 16 checkpoint: Stage 5 portable operators.** Standalone Q1
heat and elasticity prototypes now run state solves, energy derivatives and
OC updates in Kokkos on Serial and CUDA in 2D and 3D. The assembled reference
and residual gates pass; objective histories match at logged precision.
The pinned CUDA dependency needs the documented DeviceBlockVector
constructor workaround. [Report](benchmarks/portable-heat-elasticity-q1.md)
and [raw evidence](docs/assets/data/portable-q1-20261216/) record the
patch, output fields, resource limits and timings. The prototype uses
identity mapping and identity preconditioning on small boxes. Stage 5
production option coverage, scalable preconditioning and large GPU tiers
remain open.

**December 16 checkpoint: suite run and Q2 solid probe.** All 16 indexed
cases run on Serial, with an optimized two-hotspot replacement independently
checked at two grids. The combined audit checks volume and residuals;
four cases reach the design-change stop and twelve reach their budgets.
The [suite report](benchmarks/benchmark-suite-run.md) records the limits.
A 316,884-DoF [Q2 half-MBB solid probe](benchmarks/mbb-q2-level3-probe.md)
uses 1.28 GiB peak RSS under the 4 GiB cap and passes equilibrium. The
normal Q2 case limit remains level 2; the native probe is restricted to
the measured 60×20 level 3 case. Full convergence and published reference
qualification remain open.

**December 16 checkpoint: benchmark and optimizer inventory.** The
[16-input index](benchmarks/suite-manifest.json) validates case schemas and
hashes and links each comparison report. A [benchmark manifest template](benchmarks/benchmark-manifest.md)
defines the per-case provenance, setup and units, mesh and filter, initial
design, tolerances, expected artifacts, and run settings, with a JSON Schema
and a filled example; each case is labeled a reproduction, adaptation, or
internal reference. The [manifests/](benchmarks/manifests/) directory now
holds one manifest per suite case (16 total), generated from the archived
2026-12-16 suite run and checked against the frozen index by
`tools/validate_benchmark_manifests.py`; none is a `reproduction`. A [matched optimizer screen](benchmarks/optimizer-family-screen.md)
records OC, MMA, GCMMA, ESO, BESO and connected BESO at two sizes, including
failed realizations. Binary and continuous methods use different material laws
and starts in the filtered screen; all runs reach the budget. The
[research report](benchmarks/research-report.md) summarizes scope and limits.
Published reproduction, convergence and full method qualification remain open.

**December 16 checkpoint: implicit design and matched methods.** Fixed-domain
cut elasticity now runs filtered MMA with cut-area volume and checked
sensitivities; the 30-update pilot reduces compliance 438.19→143.41. Serial
and CUDA design updates agree within 6.17e−11 in compliance. Heat design
backend parity also passes; both PDE solves remain on CPU. See the
[elasticity pilot](benchmarks/implicit-elasticity-nested-nand.md) and
[heat parity](benchmarks/implicit-heat-backend-parity.md).

The [matched mesh screen](benchmarks/method-mesh-screen.md) covers heat and
elasticity NAND/SAND at 8×4 and 16×8. The longer heat NAND run reaches its cap;
both SAND runs fail line search and have large stationarity estimates.
Elasticity NAND reaches its change stop. The [implicit heat comparison](benchmarks/implicit-heat-method-comparison.md)
also remains a bounded screen with substantial cut/conformal gaps. These
results do not close the full method qualification gate. Retain the existing
production SAND stop conditions.

Clean release reproduction completed from detached revision
`afe3dadb233097202366ba488d4909d6dc4649bb`. All eight runs returned zero;
the numerical audit passes and the figure matches. Large default reached
change tolerance at 267 updates; high cost reached its 225-update cap.
The SAND slice is feasible but misses stationarity. See the
[release evidence report](benchmarks/release-evidence.md) and
[complete archive](docs/assets/data/clean-release-20261216/).
The full release gate remains open.

**Task 7.3 elasticity interface pilot, December 16.** Three area controlled
steps reduce plate cutout compliance from 38.38165 to 38.21504. The unit
shape derivative differs from centered differences by 2.07%; independent
body fitted refinements confirm the decrease with a 0.46% final response gap.
General contours and exact discrete shape derivatives remain open. See the
[elasticity pilot](benchmarks/elasticity-interface-evolution.md).

**Task 7.3 heat interface pilot, December 16.** Three accepted steps reduce
cut compliance from 1.62604 to 1.57487 while sampled area drift stays below
0.000516. A conformal refinement ladder independently confirms the decrease;
the finest result differs by 0.68%. Circular void seeding and repeated
redistancing also pass a separate geometry test. See the
[pilot report](benchmarks/heat-interface-evolution.md).

**Task 8.D.5 mean-temperature study, December 16.** The 32×16 and 12³
120-update runs report original-problem KKT estimates and remain response-inactive.
The 2D normalized stationarity estimate is 0.0107; 3D is near roundoff on
its bound-active field. Active response qualification remains open. See the
[study](benchmarks/constrained-heat-original-inequality-kkt.md).

**Task 8.D.2 two-sink refinement, December 16.** The 48×32 design reaches
change tolerance at 109 updates and matches independent Q1 responses. A
connected mask repair retains 614 cells (39.97% area) and passes per-sink
heat balance. The raw 0.5 threshold has two components. See the
[two-sink report](benchmarks/heat-two-sinks-2d.md).

**Task 8.B.7 displacement constraint, December 16.** The 32×16 case reaches
change tolerance at 104 updates and independent Q1 responses agree within
1.08e−8. The bound is inactive at the solution; a tighter bound failed MMA
move feasibility. See the [constraint report](benchmarks/displacement-constraint-cantilever-2d.md).

**Task 8.C.2 bridge slab, December 16.** Independent 3D bridge solid sweeps
preserve the deck and supports and pass force and moment balance at both
meshes. Threshold 0.5 exceeds the nominal volume; native refinement remains
limited to 216 cells. See the [bridge report](benchmarks/bridge-topology-reference.md).

**Task 8.C.1 prismatic cantilever, December 16.** Two centered-load meshes
reach the change tolerance and match independent Q1 responses within 2.39e−9.
The fine solid passes force balance; compliance changes 2.65% across meshes.
See the [cantilever report](benchmarks/prismatic-cantilever-3d.md).

**Task 8.E.2 cooled cube, December 16.** The 12³ uniform Q1 response matches
the analytical discrete solution within 1.23e−14. Integrated face reactions
and solid heat balance pass 1e−8 gates; raw boundary gradients undercount
the initial flux by 4.17%. See the [cooled cube audit](benchmarks/cooled-cube-reference.md).

**Task 8.E.1 localized heat sink, December 16.** Independent Q1 assembly matches
10³/20³ Park inspired cube responses within 1.42e−8. The 20³ run reaches
its cap. Threshold 0.25 fails surface validation after component cleanup; a
0.8 mask passes solid heat balance with volume 0.12. The source and footprint
conventions differ from the paper. See the [localized sink report](benchmarks/heat-local-sink-3d-reference.md).

**Task 8.A.2 bridge pilot, December 16.** Independent 2D and 3D Q1 bridge
adaptations now use a passive deck, bottom supports and distributed loading.
The 2D fine run reaches its 60-update cap; 3D runs reach the change tolerance
but compliance changes by 15.09% on refinement. Native bounded 2D/3D
cases now match independent initial Q1 responses and replay checkpoints.
Native 80×16 also matches the independent initial response. Source matching,
native 3D refinement and solid reanalysis remain open. See the [bridge report](benchmarks/bridge-topology-reference.md).

**Task 2.D.5 indicator extension, December 16.** Independent nested Q1 energy
checks now cover 2D and 3D heat and elasticity. The weighted heat policy is
available in both dimensions and passes replay and derivative checks. On the
3D heat fixture it improves rank correlation from 0.157 to 0.757, while
selected energy falls from 37.2% to 34.2%. Broader estimator qualification
remains open. See the [adaptive report](benchmarks/local-adaptive-refinement.md).

**Task 2.D.5 estimator check, December 16.** A bounded independent nested Q1
energy check found the original 2D heat ranking selected 9.62% of the energy
difference in its top quarter. A new coefficient weighted policy selects 64.0%
on the same frozen design and passes native ranking, derivative and restart
checks. This is one fixture; broader estimator validation remains open. See
the [adaptive report](benchmarks/local-adaptive-refinement.md).

**L-bracket realized stress correction, December 16.** Global DoF sampling
replaces an invalid local-vector lookup. Load scaling and direct/iterative
stress agreement pass the native regression. The corrected 20×20 threshold
0.3 peak is 68.54. The 80² and 160² sweeps pass equilibrium at thresholds
0.2–0.6; high thresholds sharply reduce stiffness and 0.7 is rejected for
point contact. Sampled peaks remain mesh sensitive. See the
[threshold sweep](benchmarks/l-bracket-optimized-refinement.md).

**Task 2.D.5 adaptive hp increment, December 16.** The bounded selector now
promotes children of the highest ranked half of selected parents to Q2.
Four heat and elasticity cases in 2D and 3D pass checkpoint replay, residual,
volume and fixed-selection derivative checks. Frozen responses and DoFs are
archived in the [adaptive report](benchmarks/local-adaptive-refinement.md).
The transition audit confirms automatic coarsening and demotion on the 3D
fixtures as rankings change. Estimator validation remains open.

**Task 2.D.3 published Q9 comparison, December 16.** A half-MBB case now
matches the geometry, material and 26×78 Q9 design grid of Kurdi (2015).
Native fixed-penalty runs give 195.50 and 199.46 versus the published 197.2;
an independent Q9 OC restart gives 195.76. Fixed-field assembly agrees with
the native results within 4.9e−11 relative. Update and restart conventions
differ, so exact reproduction remains open. See the
[published comparison](benchmarks/mbb-q9-kurdi-reference.md).

**Task 2.D.5 adaptive increment, December 16.** Bounded 2D and 3D heat and
elasticity now select parents from a coarse solution using flux or traction
jumps. All four case histories pass residual and volume gates and replay
byte for byte; finite differences check derivatives on a fixed selection.
The 2D heat selection is less accurate than the fixed local policy on its
frozen fixture. Adaptive hp selection and coarsening remain open. See the
[adaptive refinement report](benchmarks/local-adaptive-refinement.md).

**L-bracket refinement, December 16.** The 2D 40/80/160 true-notch stress
cases now share a physical filter and normalized stress bound. All 101 rows
per case pass feasibility and state checks; 80-to-160 compliance changes by
−0.489%, and conservative threshold agreement rises to 99.19%. The runs
remain limited to 100 updates. Independent 3D sharp-solid Q1 checks at
threshold 0.3 pass equilibrium on 20×20×2 and 40×40×4; thresholds 0.5 and
0.7 disconnect the support and load anchors. See the
[refinement report](benchmarks/l-bracket-optimized-refinement.md).
The 60×60×6 native 3D pilot preflight passed under 4 GiB; its 100-update
run hit the 3,600 s cap (exit 124) before writing history or density. The
resolved input and failure record are archived in
`docs/assets/data/l-bracket-3d-60-timeout-20261216/`. New progress output
retains completed rows during future runs. A separate five-update 60-grid
screen completed in 88.16 s under the 600 s cap; all rows pass feasibility and
residual gates. Its compliance differs by +0.48% from update 5 of the 40-grid.
The sharp 0.3 mask passes equilibrium; 0.5 and 0.7 disconnect. See the
40-grid run. Do not restart the 100-update run. Optimizer convergence, general
3D realization and continuous peak stress remain open. Continue the active
2.C.3 coverage work and subsequent stage gates below.

**Latest continuation, December 16.** The resumed 512×256 2D heat stress run
completed 550 updates in 2,470.1 s under the 4 GiB cap. It passed the volume
and recomputed residual gates (volume 0.4000000000000044, maximum residual
4.937e−9) and produced valid density VTU output. It stopped at the configured
iteration limit, with maximum change 0.1, so the 0.01 convergence gate remains
open. Peak app RSS was 257,400,832 bytes. The history and execution record are
archived at `docs/assets/data/c3-heat-stress-550-20261215/`; see
`benchmarks/c3-large-move-screen.md` for context. The active 2.C.3 work still
needs qualified convergence at large scale and unresolved remaining checklist
items below.

The unpreconditioned 512×256 matrix-free 2D elasticity CG probe also failed
before the first optimization update: its initial solve reached the 3,000-step
inner cap with residual 0.0115762 against 5e−9. It used 183,451,648 bytes RSS
and stopped after 65.6 s. The case, resolved inputs, manifest and resource
trace are archived in `docs/assets/data/c3-plain-cg-2d-20-20261216/`. This
explicitly confirms that plain CG remains unqualified; see
`benchmarks/plain-cg-2d-elasticity-probe.md`.

The L-bracket candidate now has fixed-density and optimized-design stress
refinement evidence. The independent volume-normalized reference changes
0.020% from 160² to 320² in 2D and 0.67% from 40×40×4 to 60×60×6 in 3D.
Native 2D and 3D case runs use volume-normalized log-mean-exp and share one
physical stress bound across 20 and 40 grids. Every history row passes the
stress and volume gates. Final responses differ by 0.00050% in 2D and 0.00605%
in 3D. Fine-to-coarse density transfer gives 96.1% threshold agreement in 2D
and 95.3% in 3D; both comparisons remain fixed-budget evidence, not convergence
certificates. The KS response does not conservatively bound sampled peak
stress. A 2D threshold-0.3 realized-solid stress screen now reports 68.5396
maximum sampled stress over 572 Gauss points; threshold 0.5 creates a point
contact rejected by the profile tracer. Refined threshold sweeps and independent 3D sharp-solid checks are recorded in the refinement report. See `benchmarks/l-bracket-stress-mesh-study.md`,
`benchmarks/l-bracket-stress-reference.md`, and the reproducible ladder in
`benchmarks/l_bracket_stress_mesh_study.py`.

## Previous pause checkpoint, December 15

The user later resumed this goal. At the pause, all owned scale-run process
groups had been stopped. Interrupted records below remain preserved.

The 3D elasticity multigrid pilot and both 20-update large probes passed.
The full serial build, 263 CTests and 365 Python tests passed, with 14 Python
skips. The published implementation is commit `249fde3`.

Three runs were interrupted without final execution records.

- The old 3D elasticity default repeat in `/tmp/to_d2_c3_extended_20261215`.
  Its fresh run and the two 2D elasticity fresh runs have execution records.
- The updated 2D heat stress run in `/tmp/to_d2_heat_reuse_20261215`.
- The 3D MG default fresh run in `/tmp/to_d2_mg3d_convergence_20261215`.

Partial directories contain logs and resolved inputs. The scheduler refuses
unrecorded output directories. Preserve them and use a new output directory
when resuming. Keep the original executable hashes and 3,600-second per-case
caps. The old baseline is `build/repo-serial/topd2`, the heat executable is
`/tmp/to_d2_transfer_topd2_20261215`, and the MG executable is
`/tmp/to_d2_mg3d_topd2_20261215`. Check their hashes before running.
The remaining 2.C.3 convergence gates are open.

## Start here: next work session

**December 24 checkpoint — Stage 5.B KS smoothing.** Separate 0.5 and 0.2
KS cases reduce the 10-update compliance gap. Both pass independent final
checks and both fail full backend parity on density. Their bounds differ
from the original response. [The report](benchmarks/bracket-device-principal.md)
records the screen. Original constraint parity remains open.


**December 24 checkpoint — Stage 5.B pre-divergence fields.** Independent
reanalysis at update 8 finds a 23.2% stress-gradient difference for a maximum
density difference of 1.27e−4. KS sample weights differ by 0.0378 total
variation. Top eigenvalue gaps are large. [The report](benchmarks/bracket-device-principal.md)
records the sensitivity. The initial source of backend differences remains
unverified.


**December 24 checkpoint — Stage 5.B line search.** Optional candidate
tracing finds the first different accepted step at update 9, with Serial
accepting 0.0625 and CUDA 0.125. Tracing leaves each history unchanged.
[The report](benchmarks/bracket-device-principal.md) records the candidates.
The cause of the earlier candidate differences remains open.


**December 24 checkpoint — Stage 5.B solver diagnostic.** The 3D portable
bracket accepts CG tolerance and iteration controls. Tightening to 1e−12
leaves the first cross-backend compliance gap above 1e−6 at update 9.
Both fixed-field gradients agree with independent Q1 within 7.1e−10 in
relative norm. Both builds pass focused tests. [The report](benchmarks/bracket-device-principal.md)
records the evidence. The trajectory divergence remains unexplained.


**December 24 checkpoint — Stage 5 2D principal constraints.** Four
40-update plane-stress bracket runs pass independent Q1 checks and backend
trajectory parity. Normalized KS is feasible while sampled extremes exceed
the bounds. See [the report](benchmarks/l-bracket-stress-objectives.md).
The 3D trajectory discrepancy remains open.


**December 24 checkpoint — Stage 5.B repeatability.** Maximum-principal
40-update repeats reproduce each backend's own history and density exactly.
Cross-backend compliance diverges above 1e−6 at update 9. The cause remains
unverified. See [the report](benchmarks/bracket-device-principal.md).


**December 24 checkpoint — Stage 5.B principal trajectory.** Four 40-update
3D bracket runs pass independent final reassembly and history feasibility
checks. Both principal responses fail the 1e−6 Serial/CUDA trajectory parity
gate at this budget. Normalized KS does not bound sampled extremes.
[The report](benchmarks/bracket-device-principal.md) records the differences.
Investigate repeatability and sensitivity before claiming longer-run parity.


**December 24 checkpoint — Stage 8 fixed MBB solid.** Q1 and Q2 solid
refinement screens retain the same 240×80 mask. Independent Q1 level 1
agrees within 3.47e−11. Compliance increases with refinement under point
loads and supports. Higher assembled levels remain outside this measured
screen. See [the report](benchmarks/mbb-full-independent-reference.md).


**December 24 checkpoint — Stage 8 full MBB.** The 240×80 adaptation
completed 500 updates on both backends and reached the iteration cap.
Independent Q1 density and solid checks pass. The final change is 0.02555,
above the 0.01 stop threshold. See [the report](benchmarks/mbb-full-independent-reference.md)
and [run archive](docs/assets/data/mbb-full-refinement-20261224/).
Point-load sensitivity and optimized convergence remain open.


**December 24 checkpoint — Stage 8 solid cross-check.** Independent sparse
Q1 assembly agrees with native reanalysis for both connected two-sink masks
within 1.7e−12 relative. The regional solid tool now accepts explicitly
identified connected heat masks and reports per-sink reactions. Both regional
regression checks pass. See [the report](benchmarks/heat-two-sinks-2d.md).


**December 24 checkpoint — Stage 7 polygon variation.** A new fixed-topology
polygon-area derivative passes centered differences on an annulus on both
builds. [The report](benchmarks/levelset-polygon-area.md) distinguishes it
from sampled area and PDE derivatives. Next investigate discrete PDE
response differentiation with the same geometry and quadrature.


**December 24 checkpoint — Stage 7 translated contour.** The new
`levelset_translation2d` regression passes on both builds. Maximum field
error decreases from 1.49e−3 to 7.69e−5 over 33–129 nodes with a jointly
refined time step. See [the report](benchmarks/levelset-translation.md).
This is a one-step circle check. General contour evolution and exact
discrete PDE shape derivatives remain open.


**December 24 checkpoint — Stage 8 two-sink refinement.** The 96×64
Serial and CUDA design runs reached change tolerance in 159 updates.
Independent Q1 agreement, backend parity, connected volume repair and solid
heat balance passed. Compliance changed by 0.0473% from 48×32. See
[the report](benchmarks/heat-two-sinks-2d.md) and
[the archive](docs/assets/data/two-sink-fine-20261224/).
Two meshes do not establish mesh independence. Stage 7 interface convergence
and the wider Stage 8 benchmark and release gates remain open.


**December 24 checkpoint — Stage 8 third two-sink mesh.** The 144×96
case stopped at update 182 with compliance 1.68102318, a 0.0231% change
from 96×64. Sparse independent Q1 assembly and an asymmetric dense/sparse
regression pass. Connected repair retains 40.0029% area and independent
solid checks pass. See [the report](benchmarks/heat-two-sinks-2d.md)
and [the archive](docs/assets/data/two-sink-finest-20261224/).
Stationarity and literature matching remain open.

**December 24 checkpoint — Stage 2.D.3 Q2 refinement.** Optimized
half-MBB Q2 cases now cover 60×20, 90×30 and 120×40 with fixed physical
filter and change tolerance. Independent compliance checks pass within
5.54e−9 relative. Changes are −1.116% then +0.306%, so mesh independence
and stationarity remain open. See the [Q2 report](benchmarks/mbb-q2-independent-reference.md).
The second Kurdi Q9 grid gives 195.119 versus published 194.8, with an
independent response check. See the [published comparison](benchmarks/mbb-q9-kurdi-reference.md).

**December 24 checkpoint — Stage 8.B.7 active displacement.** Structured
2D MMA warm starts and a nested two-constraint dual solve support staged
displacement tightening. The final 32×16 stage reaches the bound 26
within numerical tolerance on both backends. Independent Q1 checks and
final history parity pass. Both runs hit 300 updates, so stationarity
and mesh qualification remain open. Intermediate stages are infeasible
or fail parity. See the [report](benchmarks/displacement-constraint-cantilever-2d.md)
and [archive](docs/assets/data/displacement-active-20261224/).

**December 24 checkpoint — Stage 8.B.7 refinement.** A verified
cell-center transfer and staged MMA restart extend the active displacement
bound to 64×32. Independent Q1 checks and backend parity pass. Compliance
is 7.48911 versus 7.44453 at 32×16, a 0.599% increase. Both final runs
hit the update cap. Stationarity and mesh independence remain open.
See the [report](benchmarks/displacement-constraint-cantilever-2d.md).

**December 24 checkpoint — 3D bracket uniform-origin study.** Tight
uniform starts fail the native feasibility preflight. Relaxed starts,
external feasibility restoration and a bounded native replay now give
unit-step stationarity 0.001206 (maximum) and 0.05494 (minimum).
Both stop at 20 updates and miss 0.001. Independent audits pass.
The maximum path also requires an iteration-limited SLSQP solve.
See the [report](benchmarks/bracket-3d-slsqp-reference.md).

**Historical stress-problem candidate, December 15.** The [corrected 2D study](benchmarks/l-bracket-filtered-stress.md) and [3D sharp replay](benchmarks/l-bracket-3d-case-realization.md) supersede the optimization and realization status in this entry.

The user identified the 2D and 3D
true-notch L-brackets as strong stress-test candidates. The repository has
independent reference checks, native constrained 2D cases, and a fixed-geometry
3D case-file pilot. All seven focused L-bracket CTests pass.

The earlier 40×40 2D feasibility result used the unnormalized aggregation and
is retained as legacy evidence; it is superseded by the current mesh-consistent
cases in the latest continuation above. The earlier 20×20×2 3D pilot used the
unnormalized conservative KS measure and matched its archived history and
density. Its maximum true residual is 4.33e−13 and normalized stress residual
is 4.58e−7. It is superseded by the current normalized 20×20×2 and 40×40×4
case-file runs. The preserved baseline executable lacks the L-bracket stress
case integration and must not be used for these cases.

Open work is optimized-design convergence over more 2D meshes, a finer 3D
reference/optimization rung, broader 3D case-file support, and realized-solid
stress checks. The current KS response does not bound sampled peak stress.
See `benchmarks/l-bracket-stress-reference.md` for limitations.

**Current checkpoint, December 15.** Task 2.C.3 remains active. The preserved
baseline scheduler in `/tmp/to_d2_c3_extended_20261215` is stopped. Its 2D
default and stress runs reached their 750- and 350-update caps, while the 3D
default reached change tolerance. No process is active against that directory.
The fresh 3D MG convergence scheduler used the immutable executable
`/tmp/to_d2_mg3d_topd2_20261215` in
`/tmp/to_d2_mg3d_convergence_resume_20261215`, with the 3,600-second case cap
and 4 GiB memory limit. Its default fresh and repeat runs completed in 723.4 s
and 720.6 s. Both passed residual and volume gates and reached change tolerance
at update 267. Their histories are byte-identical, and all 268 solver rows
match after excluding timing fields. Against the preserved CG-Jacobi history,
maximum absolute compliance difference is 1.10e−10 and maximum volume
difference is 1.56e−14. The 350-update high-cost stress run reached the one-hour cap with exit −9 and
no completed response or manifest, so its repeat was skipped. The 225-update
extension completed in 2,712.5 s at the 225-update limit. It passed volume and
true-residual gates, with final compliance 0.2628050649, volume 0.4000000000000015,
maximum residual 4.9849e−9, and maximum design change 0.1. Its archive is
`docs/assets/data/c3-mg3d-stress-225-20261215/`. The 0.01 change tolerance
remains open.
The OC move-limit screen completed in `/tmp/to_d2_oc_reuse_20261215`
with an immutable copy of the updated binary. Three limits converged at
128×64, and 0.02 reached the cap. See the
[screen report](benchmarks/oc-move-screen.md). Both studies use one thread
and a 4 GiB process cap. Do not duplicate running jobs.

Projected elasticity now reuses the current state when beta is unchanged.
The [solve-reuse comparison](benchmarks/projection-solve-reuse.md) records
identical small-fixture histories and reduced solve counts. The focused
regression passed. The full serial rebuild and all 254 CTests passed after
linking finished. The same reuse is now implemented for heat, with exact
small-fixture history parity. The second full CTest run passed all 254 tests.
The updated 2D high-cost run used the immutable executable
`/tmp/to_d2_reuse_topd2_20261215` and finished in
`/tmp/to_d2_c3_reuse_20261215`.

The updated 512×256 high-cost run completed at 350 updates with change 0.1.
Its history is byte-identical to the baseline, while state solves fell from
701 to 353. The [large comparison](benchmarks/c3-projection-reuse-convergence.md)
records the residuals and resources. The baseline finished within its cap.
An exploratory 256×128 MMA move screen ran to 550, beyond the original
350-update cap. Its values at update 350 all miss tolerance. The 512×256 MMA
0.03 move-limit candidate completed 350 updates in 2,283.7 s with maximum
change 0.03. The 512×256 OC 0.05 and 0.03 cases each completed 750 updates
with their changes at the move limits. None reached the 0.01 tolerance. See
the [large move screen](benchmarks/c3-large-move-screen.md).

Independent work on 2.D.4 now includes a case-runner path for rectangular
2D heat with separate design and analysis grids. The checkpoint replay crosses
the coarse-to-local transition and matches the uninterrupted output byte for
byte. The [local heat report](benchmarks/local-heat-case.md) documents its
fixed sink, source and refinement-region limits. For 2.D.5, the 8×8 selected
hp comparison evaluates one frozen uniform-policy design across five meshes
and compares separately realized solids. The hp response differs from uniform
Q1 by 2.22% using 193 versus 289 DoFs. All five thresholded masks match after
four sink attachment cells are added. Broader policies and physics remain open.
The serial build, all 255 CTests, and 364 Python tests pass with 14 skips.

The next 2.D.5 increment adds a 2D plane-strain elasticity transfer fixture
using the shared physical design filter. Its hp gradient and load checks
pass. On the fixed 6×4 design, hp uses 162 DoFs versus 234 for uniform Q1,
but compliance differs by 8.74%. See the
[elasticity transfer report](benchmarks/local-elasticity-transfer.md).
The full 256-test CTest run passed. Case integration and geometry comparisons
for the 2D elasticity path are recorded below.

The 2D elasticity case path now passes checkpoint replay and the 257-test
suite. The [policy comparison](benchmarks/local-elasticity-transfer.md)
evaluates a frozen uniform design and reoptimizes each policy. Hp differs
from uniform Q1 by 4.00% at 386 versus 578 DoFs. All threshold-0.5 solids
fail connectivity. At 0.3 the solids are valid after attachments, but their
area is far above the target. The threshold sweep preserves these failures.
The [3D local transfer comparison](benchmarks/local-transfer-3d.md) now
covers heat and elasticity on fixed design grids with case-runner replay.
Selected hp differs from uniform Q1 by 1.85% for heat and 6.56% for
elasticity. The heat masks match at threshold 0.5, while the elasticity
masks fail connectivity until threshold 0.35 and then exceed the volume
target. These bounded comparisons leave general refinement and convergence
qualification open.

The [large move screen](benchmarks/c3-large-move-screen.md) completed.
OC 0.05 and 0.03 reached 750 updates with changes 0.05 and 0.03.
MMA 0.03 reached 350 with change 0.03. None qualified. The baseline 3D elasticity extension repeat and updated 2D heat high-cost run
were interrupted at the pause and have no final execution records. Their partial
outputs are preserved in `/tmp/to_d2_c3_extended_20261215` and
`/tmp/to_d2_heat_reuse_20261215`. Use a new output directory to rerun them.

The [3D elasticity multigrid pilot](benchmarks/elasticity-multigrid-3d.md)
now passes fixed-operator and optimization parity checks. On 8×4×4, CGMG
uses 9–12 iterations per solve versus 54–59 for CG-Jacobi. Uniform element
matrices are reused for 3D sensitivity evaluation. Both 20-update large
probes passed residual and volume gates. The default probe matches the
earlier Jacobi history within 4.85e−10 relative. The completed default fresh/repeat histories and time-censored high-cost stress
attempt are in `docs/assets/data/c3-mg3d-convergence-20261215/`. The earlier serial
build and all 263 CTests passed. The current Python rerun passed 351 tests and
238 subtests, with 14 skips.

The [512×256 connected BESO solid screen](benchmarks/beso-connected-solid-512x256.md)
now passes volume, connectivity, checkerboard, attachment, watertightness and
independent equilibrium checks at 35 updates. The best restored design is from
update 32; solid compliance is 2.69986. The scale collector now validates
restored BESO histories and their final reanalysis solve. A matched 35-update OC/SIMP3 control at the same 52,428 cells has solid compliance
2.67607 versus 2.69986 for BESO (+0.89%). Both pass the solid audit; BESO has
2.04× the exposed-edge perimeter per solid cell. The comparison is fixed-budget
evidence; convergence and broader topology quality remain open. See the
[control archive](docs/assets/data/beso-oc-control-512x256-20261216/comparison.json).

**Active task: 2.C.3, remaining large-grid switch coverage.** The 6.B.4
A–D queue is accounted for below. Follow the stage dependencies in order.
Regularization, density mapping and iterative solver screens are complete.
The output modes and the large-grid convergence gates have been audited.
Plain 2D elasticity CG remains unqualified: the latest 512×256 probe failed
its initial solve at the 3,000-iteration cap. See the archived trace and
`benchmarks/plain-cg-2d-elasticity-probe.md`.

The [in-memory realization tests](benchmarks/c3-output-memory.md) now cover
final density output on/off combined with realization on/off for heat and
elasticity in both dimensions. The new final-output-plus-realization cases
passed at 512×256 and 64×32×32 under 4 GiB, with valid density VTUs and solid
reanalyses. The full matrix records all 128 defined scientific option pairs
per large grid. Checkpoint on/off is covered for supported 2D elasticity; heat
and 3D checkpointing remain unsupported by the current case path. The earlier
[in-memory realization test](benchmarks/density-memory-realization.md) also
checks saved-field and no-density-output paths for both physics and dimensions
and both MBB variants. Cellwise densities agree within VTU Float32 precision.
Geometry and reanalysis artifacts match byte for byte. The structured transfer
allocates a temporary triangulation and density buffers only when requested.
New artifacts are in
`docs/assets/data/c3-output-memory-final-realization-20261215/`.

The [regularization probes](docs/assets/data/c3-regularization-20261214/README.md)
cover none, gradient and double-well on all four large grids, alongside the
existing phase-field screen. All 12 completed four updates at volume 0.4.
Two 2D elasticity first attempts exceeded the 1e−8 true-residual gate;
the 5e−9 requested-tolerance retries pass. The runs used a serialized 4 GiB
process cap and one thread. See [the report](benchmarks/c3-regularization.md)
for commands and measurements. These are switch probes, and convergence
remains open.

The [mapping probes](docs/assets/data/c3-mapping-20261214/README.md)
cover identity, sensitivity, density and fixed/continued single projection
on all four grids. All 20 passed the volume and true-residual gates at four
updates. The [report](benchmarks/c3-mapping.md) records measurements and
reproduction. Existing robust projection probes cover the remaining mode.

The [solver screen](docs/assets/data/c3-solvers-20261215/README.md)
enumerates valid iterative operator/preconditioner pairs. Generic Q1
elasticity now uses deal.II matrix-free evaluation with cellwise modulus.
Small 2D/3D assembled parity tests and the Q2 reference tests pass.
The optimized two-update Q1 probes match assembled objectives within
1e−10 relative. Both CG-Jacobi 20-update cases and the 3D plain-CG retry
pass; 2D plain CG failed at 6,000 and 30,000 iterations. The latter took
1,809.64 s and ended with residual 2.54e−10 absolute. Use CG-Jacobi for
that case. Failed and time-censored attempts are archived with the
[report](benchmarks/c3-solvers.md).
The [large checkpoint check](benchmarks/c3-checkpoint-large.md) passed
at 512×256 with 20 updates. The resumed history and summary match the
uninterrupted run byte for byte, with 21 matching solver rows after timing
fields are excluded. A routine resumed run also exports a solid without a VTU.
The manifest inventory identified missing scientific pairs. The preflighted
129-case schedule in `cases/c3-pairs/` is running sequential two-update
probes under 4 GiB and 360 s per run. All 129 passed the residual and volume gates.
The [partial archive](docs/assets/data/c3-pairs-20261215/summary.json)
records their measurements and covers all 128 defined scientific pairs per grid.
Optimization-only runs now skip heat design
file writes as well. Record failures and promote repaired
combinations to 20 updates. Default and high-cost convergence cases are
preflighted in `cases/c3-convergence/`; run and repeat them after the
pair screen, with the existing 3,600 s large-run budget.

The [large in-memory realization checks](benchmarks/c3-output-memory.md)
passed for elasticity and heat in both dimensions. All four produced
watertight solids and balanced independent reanalyses without density VTU.
The [convergence archive](docs/assets/data/c3-convergence-20261215/summary.json)
records the 512×256 default and high-cost 150-update runs. Both 2D elasticity
stacks reached the cap with maximum change 0.1, above the 0.01 tolerance.
Completed fresh/repeat histories match. The 3D high-cost fresh run hit the
one-hour limit. Both 3D heat stacks reached tolerance at update 11.
The [20-update 3D stress screen](benchmarks/c3-stress-screen.md) passed
residual and volume checks.

The [extended convergence archive](docs/assets/data/c3-convergence-extended-20261216/summary.json)
uses the preserved `build/repo-serial/topd2` (SHA-256
`8fa3693b7c6be8b029cab2093b4af8bde2a180e9a56940f8dfd6ea378234981f`).
The 2D elasticity default and stress runs reached 750 and 350 updates with
maximum changes 0.05205 and 0.1. The 3D elasticity default reached change
tolerance at 267 updates (0.009774), and its fresh and repeat histories are
byte identical. The 2D heat default reached its 1,600-update limit with change
0.02881. All five completed executions pass residual and volume qualification.
The 2D heat stress run completed 550 updates at the iteration limit with
maximum change 0.1, objective 1.93220 and qualified residual/volume. Its history
is byte identical to the prior screen despite a different executable hash. Both
stress VTUs pass XML validation and archived compression hashes match. The prior
[550-update heat stress screen](benchmarks/c3-large-move-screen.md) was
iteration limited. Large-grid convergence remains unqualified for the
iteration-limited stacks. See the [extended report](benchmarks/c3-extended-convergence.md).

The [2D and 3D L-bracket stress reference](benchmarks/l-bracket-stress-reference.md)
checks true-notch Q1 stress adjoints and bounded constrained optimization
pilots. The 3D shared-through-thickness design converged; the independent-cell
design reached its iteration limit. Native 2D plane-stress constraints pass
adjoint and case-runner checks. Their aggregation is now explicitly
volume-normalized log-mean-exp, with one physical limit shared by 20×20 and
40×40 cases. Both 100-update runs pass all history-row stress and volume gates
and remain iteration-limited. The native 3D true-notch pilot retains its
conservative sampled KS measure and is independently checked against the
reference at bounded meshes. Fixed-density mesh screens show the 2D reference
is approaching a limit and the 3D trend improves with refinement, but optimized-design mesh convergence, sampled-peak guarantees, and broader 3D case integration remain open. Stress sampling on one thresholded 2D realized solid is now implemented and exercised. The 20×20 feasible case at density threshold 0.3 retains 143 cells and reports 68.5396 maximum sampled von Mises stress over 572 quadrature samples; free residual is 3.11e−13 and force imbalance 5.80e−13. This is a sampled field on one realized geometry, not a continuous peak guarantee or 3D realization result. Threshold 0.5 produces a point-contact boundary rejected by the current profile tracer. The refined threshold sweep below records further 2D evidence; general 3D realization and optimizer convergence remain open.

The serialized full build, Python suite, and 254-test CPU CTest suite pass.
Earlier failures involving stale output expectations, inherited memory
limits, and nonfinite SAND JSON values were corrected. A test run overlapping
linking also hit transient executable permissions. The clean rerun passed.

The [OC move-limit screen](benchmarks/oc-move-screen.md) completed at
128×64. Limits 0.1, 0.05 and 0.03 reached tolerance in 216, 312 and 260
updates. The 0.02 run reached the cap. These results do not qualify the
512×256 grid. A large-grid screen of 0.05 and 0.03 is running in
`/tmp/to_d2_oc_large_20261215` with the immutable updated executable
`/tmp/to_d2_reuse_topd2_20261215`. It uses a 750-update and 3,600-second
cap per case. Inspect its summary after completion before selecting a setting.

A [local heat transfer reference](benchmarks/local-heat-transfer-reference.md)
now verifies a distinct design grid, inherited roles, physical filter radius,
hanging-node assembly, and checkpoint replay at a local refinement boundary.
A deal.II model and focused CTest match the independent responses and
verify the filtered derivative and checkpoint replay. The bounded case-file
integration now passes as described above. General local policies remain
open. A selected hp policy
uses Q2 on four locally refined cells and passes a filtered gradient check.
The 57-DoF response is 3.22037 versus 3.27368 for uniform Q1 refinement
at 81 DoFs. Global Q2 matches an independent assembly. Estimator-driven
selection remains open under 2.D.5. The bounded realized-geometry comparison
is recorded above.

The dated notes below are history;
the [eight-stage roadmap](#work-order-and-parallel-work) defines the broader
release gates. Finishing a ticket does not close a stage.

**Copyable assignment:** “Read AGENTS.md and the Start here section of
PLAN.md. Work through all remaining tickets A–D in order without waiting
for confirmation between tickets. Treat each exit check as a checkpoint:
verify the result, record commands and evidence, tick completed work, move
the active pointer, and immediately continue. Fix failures within scope.
If a prerequisite is unavailable, record why, leave dependent tasks unchecked,
and continue with any independent work. Respect the run caps and keep the
long solve stopped. Finish only when every ticket is completed or accounted
for. Summarize results, skipped or blocked tasks, and what would unblock them.”

### 6.B.4 — filtered elasticity SAND

The immediate question is **which quadratic subproblem (QP) makes GMRES
expensive?** The 32×16 two-load uniform-start failure reached 10,000
iterations without saving the system. A *different*, warm-start run averaged
11.3 iterations over 9,599 QPs. Neither archive can reconstruct the failed QP.
Do not combine their histories or infer difficulty from active bounds alone.

- [x] Capture and replay a control. The [20-update archive](docs/assets/data/sand-elasticity-kkt-snapshot-replay/qp30/README.md)
  has 33 QPs, none above two iterations. QP 30 is SQP iteration 17.
- [x] Reduce setup cost. Commit `eeb4cb3` cut median Woodbury setup from
  0.908 to 0.461 s and method time from 0.952 to 0.505 s on QP 30.
  The true relative residual stayed at 1.581e−8. Keep this implementation.
  [Matched timings](benchmarks/sand-elasticity-kkt-snapshot-replay.md#woodbury-setup-comparison)
  supersede the older timing for this comparison. Convergence is still open.

#### A — rank saved QPs offline (next; Python only)

- [x] Add `tools/rank_kkt_qps.py` using the Python standard library. Accept
  one optimization JSON path and positive `--top N` (default 5). Read
  `sand_diagnostics.qp_linear_trace`; see the writer in `App/main.cc`.
  Assign **one-based indices before sorting**. Rank by descending
  `linear_iterations`, then ascending QP index. Print the index, SQP
  iteration, constraint rows, iterations, retries, low-rank fallbacks,
  true residual, setup and apply seconds. Identify missing or empty traces
  with a clear nonzero exit; never substitute aggregate counters.

Exit check from the repository root:

```sh
archive=docs/assets/data/sand-elasticity-kkt-snapshot-replay/qp30
python3 tools/rank_kkt_qps.py "$archive"/*.optimization.json --top 3
```

Expect QPs 1, 2, 3 in order, two iterations each. Check an out-of-order
fixture with a tie and a missing trace too. Report that this archive has
no elevated-iteration candidate. Continue to B. No C++ build or optimizer
run is needed for A. Verified the exit command above and
`python3 tests/test_rank_kkt_qps.py` (2 tests passed). The archive has
33 QPs, maximum 2 iterations, and no elevated-iteration candidate.

#### B — capture the first expensive QP (implementation only)

- [x] Add opt-in `--kkt-snapshot-min-iterations N` paired with
  `--kkt-snapshot PATH`. Require positive N and exactly one selector
  when a selected snapshot path is supplied. Preserve the existing
  `--kkt-snapshot-qp` and independent terminal-failure capture.
  Thread the option through `tools/topd2.py`, `App/main.cc` and
  `Models/ElasticitySANDOptimization.{hpp,cc}`. In `measured_qp_step`
  in `Optimizers/DenseEqualitySQP.hpp`, use the completed QP's total
  iterations across retries. Reuse `make_snapshot` before the active set
  or L-BFGS history changes. Save only the first match, with its actual
  one-based index and a distinct capture reason. Report no match explicitly.

Exit: verify threshold equality, no match, no overwrite, conflicting
selectors and unchanged fixed-index behavior. Use small fixtures and the
existing `tests/test_dense_equality_sqp.cc`. No production trajectory.

Implemented threshold selection after a successful QP and before any
subsequent active-set or Hessian update. The total includes retries. The
result reports `no_match` or `captured` and the captured index. Failure
capture can be enabled independently with a distinct path. Serial configure
and the three targets in the session command passed under the 4 GiB cap.
`build/repo-serial/test_dense_equality_sqp` passed threshold equality,
first-match, no-match, conflict and fixed-index tests. The Python wrapper
also rejected conflicting selectors, and `git diff --check` passed.

#### C — bounded diagnostic (only after B)

- [x] Use a fresh directory under `build/` and the archived 20-update
  case above. Follow its README with the threshold selector set to 3
  instead of the fixed index. This is a no-match control. For a separate
  probe, use the [reconstructed endpoint seed](docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-schur-endpoint-probes/README.md)
  with at most 20 updates and fresh L-BFGS history. Label it a new start.
  Rank both traces with A. If neither crosses the threshold, record the
  maximum and mark D as skipped pending a qualifying snapshot. Otherwise
  continue to D. Do not increase the cap or restart the 2,400-update run.

Verified with the commands in the [diagnostic archive](docs/assets/data/sand-elasticity-kkt-threshold-20261214/README.md).
The uniform control has 33 QPs and the reconstructed-endpoint new start
has 72. Both have maximum 2 GMRES iterations, zero retries, and
`no_match` status. No snapshot was written. The endpoint input first
failed validation because its seed path was absolute. Copying the seed
beside the case fixed validation before the probe ran. Raw outputs and
resource logs are in the linked archive and
`build/kkt-threshold-diagnostic-20261214`.

#### D — compare the captured system (only if C finds one)

**Skipped pending a qualifying snapshot.** Both C traces peak at 2,
below the threshold of 3. There is no saved system to replay.

- [ ] Replay the saved JSON with `build/repo-serial/kkt_snapshot_replay`.
  Match the Woodbury result to the trace by QP index, rows, retries and
  true residual. Compare explicit exact Schur on the identical inputs.
  If replay disagrees, resolve provenance or serialization first. If only
  Woodbury struggles, inspect the low-rank correction and fallbacks. If
  both struggle, inspect constraint dependence and regularization. Do not
  relax the 1e−7 tolerance or claim a trajectory speedup from one QP.

### Session rules

For B–D, use the existing Serial Release tree. Build one target at a time
if memory is tight; never run concurrent builds. In a fresh shell:

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cmake -S . -B build/repo-serial
cmake --build build/repo-serial --parallel 1 --target test_dense_equality_sqp topd2 kkt_snapshot_replay
```

Keep `results/` and archived inputs untouched. For each completed ticket,
tick its box, move the active pointer, and leave the command, outcome and
artifact path here. If a prerequisite is missing, name it and stop that
branch. Publish new measured results per AGENTS.md. For independent work
outside this queue, use the [stage dependencies](#work-order-and-parallel-work).

## Project scope

Build a research code for **topology optimization in linear elasticity and steady heat conduction in both two and three dimensions**. Dimension is a first-class case setting: users must be able to select 2D or 3D without changing source code, and supported physics, formulations, solvers, and mesh choices must declare their dimensional capabilities. Use deal.II for finite elements, mesh and degree-of-freedom management, constraints, and integration. Use Kokkos for portable computational kernels, starting on a CPU and adding a GPU path once the numerical baseline is established. A case file should let a researcher define a new problem, choose the analysis formulation, optimizer, linear solver, inputs, dimension, supported mesh representation, load cases, objective, and constraints without editing physics source. Make routine problems quick to describe while keeping advanced options explicit and inspectable.

**Multiple load cases share one design.** Each named case can have its own boundary conditions, loads or sources, and any number of constraints. A single design must satisfy every applicable limit. For example, cap maximum stress under A and point displacement under B, even if only A contributes to the objective. See [Stage 4’s load case requirements](#load-cases-and-constraint-scope).

The repository already has `Models/`, `Optimizers/`, `Responses/`, and `Solvers/`, and pins deal.II as a submodule. Start from that revision and record it with experiment results. In this plan, **conformal** means a body-fitted mesh. **Implicit** means a background mesh whose physical domain and boundaries are defined by a level set. A separate choice determines whether the *design* uses filtered densities or an evolving level set.

## Current position and foreseeable problems

**Latest Stage 7.B.2 nested cut-heat NAND pilot (Dec 14, 2026).** A nested fixed-domain density optimizer now uses the cut-state compliance and cut-volume derivatives, maps both through a cut-area-weighted density-filter transpose, and updates with one-volume MMA. On the 33×29 off-center ellipse (190 active cut cells, 223 state DoFs, filter radius 0.16), it stops after 64 updates at a 1e−3 maximum-design-change threshold held for five updates. Compliance falls 6.13570→2.78477 at volume 0.40; final state residual and heat-balance errors are 5.53e−14 and 5.83e−14. Centered re-solves at one interior cell and one 0.00582-fraction boundary cut give compliance-gradient relative errors 1.32e−9 and 3.03e−7, and volume-gradient errors 2.71e−10 and 2.23e−7. The earlier analytic-ellipse conformal reanalysis of the final cellwise density showed a substantial unresolved mismatch: at 128×1024 (131,073 DoFs), the symmetric relative compliance gap is 18.08% (22.08% relative to cut compliance), sampled-state RMS difference is 0.217, and heat-balance error is 0.6235%; the 64×512→128×1024 state RMS shift is 9.00e−3. A matched transfer audit finds identical fields and responses from nearest-center and containing-background-cell lookup at all four meshes; the containing-cell path cuts the fine reanalysis time from 40.93 s to 1.90 s. A fixed-density cut-grid refinement prolongs the archived physical field to 257×225 while preserving its bilinear sampled geometry: compliance rises from 2.78477 to 3.37573, the final refinement shift is 1.20%, and the state RMS shift is 0.01044. The finest cut response is 0.70% below the 128×1024 conformal result, but that earlier comparison still mixes sampled versus analytic geometry and distinct flux discretizations. This is not cut/conformal parity or reoptimized mesh-convergence qualification. The API has a validated sampled-heat case mode and dedicated app command. The case-file optimizer now reaches the five-update 1e−3 design-change stop from independent uniform 0.40 starts on nested 65×57, 129×113, and 257×225 sampled grids with the same physical filter radius, after 255, 520, and 493 updates. Final compliance is 2.98968, 3.04844, and 3.10165; the 257×225 case has 10,333 active cells and 10,570 DoFs, residual 4.88e−15, heat-balance error 4.28e−13, 108.44 s wall time, and 283,876 KiB peak RSS under 4 GiB. At the first two refined levels, reoptimization lowers same-mesh prolonged-coarse-field compliance by 6.16% and 8.61%. Compliance increases 1.75% from 129×113 to 257×225; independent starts do not establish convergence to a common optimum. The original 512-cell case guard remains its default; explicit refined cases may set a guard up to 16,384. The refined runs start independently and do not establish topology or mesh convergence. A validated 65×57→129×113 latent-design initializer now transfers design density by parent cell, checks nested bilinear geometry and target-grid identity, and reapplies the fine-grid filter; it does not transfer MMA state. Its estimated unfiltered initial cut-volume fraction is 0.400611 versus the 0.40 target; after filtering the measured initial volume is 0.40000334. The matched 129×113 transferred run stops after 137 updates at compliance 3.079946, versus 520 updates and 3.048441 from the uniform start. It uses 73.65% fewer updates and 72.69% less elapsed time (8.32 s versus 30.47 s), with 2.12% higher peak RSS and 1.033% worse final compliance. This one comparison shows a work reduction with a small objective penalty, not common-optimum convergence. Cellwise transfer performance and three reoptimized mesh points are available; the matched sampled-contour conformal comparison now covers both 129×113 physical-density fields on one polygonal P1 domain through 123,553 DoFs: finest response gaps versus cut reanalysis are 0.321%/0.446%, state RMS gaps are 0.00518/0.00657, and polygon-versus-cut area differs by 0.004819%. The conformal triangles are clipped to background-cell rectangles, exactly integrating each constant-material piece for P1 stiffness, source, and density volume; boundary fluxes are split at grid crossings. The cut and conformal operators still differ (bilinear/Nitsche/ghost penalty versus straight polygon/strong Dirichlet); finest conformal heat-balance errors are 1.71%/1.83%, so higher conformal levels and operator parity remain open. Broader starts and elasticity remain open. See [the transferred-start comparison](docs/assets/data/implicit-heat-nand-refinement-129x113-from-65x57/README.md), [the pilot archive](docs/assets/data/implicit-heat-nand-pilot/README.md), [the nested mesh refinement report](benchmarks/implicit-heat-nested-mesh-refinement.md), [refined run archives](docs/assets/data/implicit-heat-nand-refinement/README.md), [the fixed-density refinement archive](docs/assets/data/implicit-heat-cut-refinement/README.md), [the optimizer](Models/ImplicitHeatNested2D.cc), and [Stage 7.B.2](docs/plan.html#task-7-b-2).

**Latest Stage 7.C.2 heat-response derivative increment (Dec 14, 2026).** The sampled heat result now reports raw and symmetric-Nitsche flux estimates for homogeneous embedded Dirichlet compliance, plus row-major nodal weights. The Nitsche-consistent recovery uses `∂n u−γ/h(u−g)` before squaring: on a shifted radius-0.57 disk, its nonuniform-speed prediction is within `7.07e−6` relative error of centered finite differences at 513×513, compared with 1.44% for the raw gradient weights. The same Nitsche correction stays within `1.3e−4` relative error across Nitsche penalties 5–20 and ghost penalties 0–1 on the 129×129 case. Unit-speed centered differences agree with the analytic disk derivative to `3.83e−6`, and a `cos(4θ)` speed mode is within `4.55e−6` at 513×513. The flux estimate still omits exact derivatives of the cut quadrature and ghost-penalty operator, so it is not optimizer-ready qualification. Only fixed-density heat is covered; interface evolution and SAND remain unchanged. See [the report](benchmarks/implicit-heat-pde-shape-derivative.md), [raw data](docs/assets/data/implicit-heat-pde-shape-derivative/README.md), [the solver](Models/ImplicitHeat2D.cc), and [Stage 7.C.2](docs/plan.html#task-7-c-2).

**Latest Stage 7.A.3 preconditioner family screen (Dec 14, 2026).** The fixed-density 169×151 severe p1 cut now also compares SSOR(ω=1.8) against Chebyshev degrees 2, 4, and 8. Across five repeats, SSOR takes 56 iterations and a 20.02 ms median solve; Chebyshev takes 221/124/78 iterations and 38.96/41.98/52.03 ms. All methods converge with normalized residuals below 9.81e−13, but no tested Chebyshev degree improves solve time. Retain SSOR for this elasticity case; the optional Chebyshev path is experimental. This one manufactured fixed-density case says nothing about the SAND KKT system, whose preconditioner is unchanged and whose production optimizer remains stopped. See [the comparison](benchmarks/implicit-elasticity-cut-chebyshev.md), [the archived cases and repeats](docs/assets/data/implicit-elasticity-cut-preconditioning/chebyshev-p1/README.md), and [Stage 7.A.3](docs/plan.html#task-7-a-3).

**Latest SAND KKT snapshot/replay instrumentation (Dec 14, 2026).** In addition to terminal failure capture, an opt-in one-based QP solve selector can now save the scaled active constraint rows, full assembled KKT RHS, Hessian diagonal, L-BFGS initial scale and secant pairs, matrix scale, regularization retry schedule, and GMRES settings before a selected solve. The replay reader accepts the prior failure schema and the new general snapshot schema. New captures and replay output carry configure-time Git revision, tracked-tree status, compiler, and build type; legacy snapshots report unknown build metadata, and this is not an executable hash. `kkt_snapshot_replay` compares the current Woodbury Schur, explicit exact Schur, and diagonal Schur on the same captured QP. Its reader and solver paths pass two-variable synthetic replays; an additional 1×1 replay confirms configure-time build metadata survives into replay output. A fresh 20-update-cap 32×16 uniform-start diagnostic now captures QP 30 (2,756 primal variables, 2,244 constraint rows). Woodbury and explicit exact Schur both converge in 2 GMRES iterations at δ=0; Woodbury takes 0.985 s versus 3.628 s for explicit exact Schur. Diagonal Schur takes 11,093 iterations across retries and requires δ=4.953e−9. This supports retaining Woodbury for this captured QP but does not diagnose the later failed QP. The old 2,400-update run was not resumed; the failed archive has no exact late-state matrix or binary fingerprint. See [the capture/replay report](benchmarks/sand-elasticity-kkt-snapshot-replay.md), [the utility](tools/kkt_snapshot_replay.cc), and [Stage 6.B.4](docs/plan.html#task-6-b-4).

**Latest Stage 7 area-shape derivative increment (Dec 13, 2026).** The sampled interface path now integrates the first derivative of enclosed area for an outward nodal normal speed and applies one explicit step with a scalar area correction. On a reinitialized 65×65 radius-0.57 circle, constant speed 0.7 gives an area derivative of 2.50608 versus centered finite difference 2.51150 (0.216% relative error). A nonuniform speed step selects correction 0.795589 and preserves sampled area 1.02008, retaining 148 interface segments. This verifies the geometric area functional only; PDE-response shape derivatives and evolution sequences remain open. The correction accuracy depends on midpoint area sampling. See [the report](benchmarks/level-set-area-shape-derivative.md), [the utility](Geometry/LevelSetEvolution2D.hpp), and [Stage 7.C](docs/plan.html#task-7-c-2).

**Latest Stage 7 interface reinitialization increment (Dec 13, 2026).** `Geometry/LevelSetReinitialization2D.hpp` now redistances a sampled field to the checked piecewise-linear interface, preserves nodal sign and grid, and rejects missing or unresolved interfaces. On an analytic radius-0.63 circle at 81×81, the test finds zero sign mismatches, a 2.06e−4 maximum near-interface distance difference, midpoint area 1.24655→1.24632, perimeter 3.95803→3.95766, and mean narrow-band gradient magnitude 0.999855 over 1,904 samples. A segment AABB hierarchy now gives exact closest-segment distances with 27.4× fewer distance evaluations than a full scan on a 257×257 case (1.55M versus 42.54M). This is geometric redistancing only; PDE shape derivatives, interface motion, and time/memory qualification remain open. See [the report](benchmarks/level-set-reinitialization-2d.md), [the utility](Geometry/LevelSetReinitialization2D.hpp), and [Stage 7.C](docs/plan.html#task-7-c-2).

**Latest Stage 7.A.2 preconditioner comparison (Dec 14, 2026).** On three 192×192 sampled cut-heat placements, Chebyshev degree 8 lowers CG counts from 70 to 38, 38, and 57 versus SSOR(ω=1.4), but it does not reduce solve or process time consistently; the most severe cut takes longer. Setup costs are negligible and residual/heat-balance checks stay below 3.54e−15/2.66e−13. Keep SSOR as the default and Chebyshev as an optional method. This is fixed-density heat evidence only; the SAND KKT preconditioner remains unchanged. See [the matched comparison](benchmarks/implicit-heat-chebyshev-comparison.md) and [replay archive](docs/assets/data/implicit-heat-chebyshev-comparison/).

**Latest Stage 7 cut-conditioning increment (Dec 14, 2026).** The sampled fixed-density heat entry point accepts up to 40,000 level-set nodes and 1 MiB sampled heat CSV inputs, and reports CG iterations, minimum nonempty cut fraction, and empty intersected cells. Twelve Serial cases extend the ellipse placement screen to 64×64, 96×96, 128×128, and 192×192 backgrounds using CG with SSOR(ω=1.2): minimum cut fractions are 5.08e−5, 9.999e−5, 1.095e−5, and 5.481e−6; maximum CG counts are 35, 47, 58, and 84; all cut quadrature is nonempty; and heat-balance errors remain below 2.7e−13. Placement compliance spans <0.005% per mesh and shifts about 0.067% from 128×128 to 192×192. A 60-run SSOR relaxation sweep at ω=0.8/1.0/1.2/1.4/1.6 across all four grids shows ω=1.4 lowers maximum CG counts versus 1.2 from 35/47/58/84 to 33/41/50/70; residual and heat-balance checks remain clean. The sampled fixed-density solver now defaults to ω=1.4, while no end-to-end speedup is claimed. This is fixed-density evidence only; no uniform conditioning or asymptotic convergence claim follows. A matched SSOR/Jacobi comparison shows lower Jacobi setup cost but 3.2–4.1× more maximum CG iterations and no consistent wall-time gain; keep SSOR as the default. See [the family comparison](benchmarks/implicit-heat-preconditioner-comparison.md). See [the sweep report](benchmarks/implicit-heat-ssor-sweep.md) and [archived cases](docs/assets/data/implicit-heat-ssor-sweep/). See [the extended fixture report](benchmarks/implicit-heat-circle-cut-fixture.md) and [archived cases](docs/assets/data/implicit-heat-cut-conditioning-64-192/).

**Latest Stage 7 sampled-case increment (Dec 14, 2026).** The off-center ellipse heat reference now loads through `tools/topd2.py run` from a case JSON and row-major signed level-set CSV. The resolved case preserves the nodal grid and bounds, stages the CSV beside the result, and records a JSON response. The 33×29 sample produces 190 active cells, 223 DoFs, compliance 1.78235084, relative heat-balance error 4.93e−15, and algebraic residual 3.56e−14. Case JSON can now select unique homogeneous-Dirichlet exterior tags 10–13. On the same clipped circle, selecting tag 10 changes compliance from 18.0360781 to 13.5106041 and selects 0.9898915 units of boundary. The fixed-density case now stages per-tag spatial temperature maps on the level-set grid. A y-varying tag-10 field gives compliance 14.4525667 on measure 0.9898915, heat-balance error 6.66e−14, and algebraic residual 1.75e−13; its boundary-cut density derivative is checked with a centered finite difference. Sampled-domain optimization, multiple embedded tags, and elasticity case loading remain open. See [the case report](benchmarks/implicit-heat-reference-case.md), [the example case](cases/implicit-ellipse-heat-reference.json), and [Stage 7.A.3](docs/plan.html#task-7-a-3).

**Latest Stage 7.A.3 cut-elasticity preconditioning result (Dec 14, 2026).** A 169×151 fixed-density screen (25,519 sampled nodes; 11,022–11,040 displacement DoFs) confirms the tuned `γ=0.625, ω=1.8` setting across three placements: 56 CG iterations at each, versus 71 for `γ=0.5, ω=1.6` and 595–4,226 without ghost penalty. The p1 cut fraction is `2.69e−8`; its no-penalty solve takes 4,226 iterations while the tuned solve takes 56. Five repeats reproduce every count, with no empty cut quadrature and maximum normalized residual `3.63e−12`. A 36-case local parameter sweep retains the same shared best setting. Four affine strain modes on the same severe p1 cut retain 57 tuned iterations versus 69–71 for the prior setting, with five-repeat solve medians 14.5–19.9% lower. The sampled elasticity loader now honors case-level `solver_options`; archived iterative cases explicitly set 10,000 iterations and `1e−12` tolerance, and representative replays reproduce the measurements. A 173×153 grid near the DoF cap reaches 11,424–11,440 DoFs; γ=0.625, ω=1.8 takes 57/57/58 iterations versus 72/72/72 for the previous setting, with 19.0–21.4% lower median solve times. Five repeats reproduce counts and residuals remain below 4.98e−12. This is fixed-density state-solver evidence only; it does not change or qualify the SAND KKT preconditioner, and no optimizer run was started. The iterative sample cap is 40,000 nodes, direct UMFPACK remains capped at 10,000, and model DoFs remain capped at 12,000. See [the report](benchmarks/implicit-elasticity-cut-preconditioning.md), [the 173×153 archive](docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-173x153/), and [Stage 7.A.3](docs/plan.html#task-7-a-3).

**Latest Stage 7 cut-elasticity increment (Dec 13, 2026).** A standalone fixed-domain Q1 plane-strain solve now applies symmetric Nitsche data on a sampled ellipse for an exact affine displacement with nonzero strain. On 502 active displacement DoFs, L2 displacement error is 1.83e−8, relative algebraic residual 2.79e−16, embedded traction error 1.66e−3, and normalized force imbalance 1.52e−5. This verifies one manufactured immersed-boundary operator case; no ghost stabilization or design optimization is included, so small-cut conditioning, clipped exterior conditions, case loading, and both-physics optimization remain open. See [the measured report](benchmarks/implicit-elasticity-cut-patch.md), [the fixture](Models/ImplicitElasticity2D.cc), and [Stage 7.A.3](docs/plan.html#task-7-a-3).

**Sampled elasticity case loading (Dec 14, 2026).** The same 33×29 ellipse now runs through the fixed-density `implicit_elasticity_reference` case path from JSON and signed nodal CSV. The result reproduces 502 DoFs, L2 error 1.83e−8, residual 2.79e−16, traction error 1.66e−3, and force imbalance 1.52e−5. Intersected cells with empty surface quadrature are rejected. The minimum cut fraction is a midpoint estimate and can read zero on very small cuts; this path does not claim a conditioning bound. Clipped exterior elasticity conditions, ghost stabilization, cut-elasticity conditioning, and optimization remain open. See [the measured case report](benchmarks/implicit-elasticity-sampled-case.md), [the example case](cases/implicit-ellipse-elasticity-reference.json), and [Stage 7.A.3](docs/plan.html#task-7-a-3).

**Clipped elasticity boundary increment (Dec 14, 2026).** The sampled elasticity reference now assigns box-side tags 10–13 and applies symmetric vector Nitsche displacement data on selected physical face portions. An x-min-clipped ellipse with tag 10 prescribed has 628 DoFs, selected face measure 0.71405, residual 2.47e−16, traction error 2.47e−3, and normalized force imbalance 6.58e−5; no cut cell has empty interface quadrature. The enclosed 502-DoF manufactured case remains unchanged. The result flags whether every physical box portion received manufactured data; unselected portions carry natural zero traction. This is fixed-density operator evidence; broader conditioning and optimization qualifications remain open. See [the clipped case report](benchmarks/implicit-elasticity-clipped-boundary.md) and [Stage 7.A.3](docs/plan.html#task-7-a-3).

**Cut-elasticity stabilization and CG comparison (Dec 14, 2026).** A vector ghost penalty now adds `γ(λ+2μ)h ∫[∂ₙu]·[∂ₙv]` over faces adjacent to cut cells, with a selectable direct reference, Jacobi-CG, or SSOR-CG solve. On a 65×57 grid with three ellipse placements (1,720–1,738 DoFs; minimum quadrature cut fractions 2.64e−7–1.47e−3), five repeated CG runs per setting show `γ=0.5` reduces SSOR iteration counts from 136/74/108 to 45/45/45 and Jacobi from 392/234/308 to 155/156/155. Median linear-solve times also fall in these matched cases. A 90-case sweep over six penalty values and five SSOR relaxations finds the shared minimum at `γ=0.5, ω=1.6`: 35 iterations on all three placements. Five repeated runs give 2.82–2.84 ms median solve time and residuals below 8.7e−13. Assembly and full-process speed are not measured. In the initial 18-run comparison, maximum algebraic residual normalized by `max(1, ||b||∞)` is 1.79e−12 and direct residuals are below 4.0e−16; the 90-case sweep peaks at 3.31e−12. This is fixed-density evidence at one grid; broader conditioning, penalty, and optimization qualification remain open. The SAND KKT solver and its preconditioner are unchanged. See [the measured comparison](benchmarks/implicit-elasticity-cut-preconditioning.md) and [the replay archive](docs/assets/data/implicit-elasticity-cut-preconditioning/).

**Latest Stage 7 conformal heat comparison (Dec 14, 2026).** A refined fixed-density comparison now refines both representations for the off-center ellipse. Conformal P1 meshes 16×128→32×256→64×512 give successive common-point state RMS changes of 4.37e−4 and 1.30e−4. Cut-Q1 backgrounds 33×29→65×57→129×113 reduce state RMS versus the 64×512 conformal field from 1.280e−2 to 5.080e−4; the maximum difference falls to 8.249e−4. At 129×113, cut and conformal areas are 0.972408 and 0.972613, and compliances are 1.83159 and 1.83371; residuals stay below 2.43e−14. This supports convergence between these two discretizations for this sampled geometry and material field, not a general error bound or continuum proof. Nested optimization and broader geometry/physics qualification remain open. See [the measured comparison](benchmarks/conformal-ellipse-heat-comparison.md), [raw results](docs/assets/data/conformal-ellipse-heat-refinement/README.md), [the standalone experiment](benchmarks/conformal-ellipse-heat-convergence.cc), and [Stage 7.B.1](docs/plan.html#task-7-b-1).

**Latest elasticity SAND derivative increment (Dec 12, 2026).** State/design Jacobian-vector finite differences and transpose dot-product checks pass for two displacement states on each of two generated Q1 plane-strain meshes (4×3 centered clipped load patch; 3×2 shifted domain with an off-center patch), with errors ≤2.1e−11 and ≤3.4e−16. The SAND operator now also returns full-space partials for its sampled plane-strain von Mises KS response. Centered directional differences at fixed density/state give state-partial errors ≤5.50e−7 and explicit density-partial errors ≤1.76e−7 across those state/mesh pairs. A separate assembled NAND adjoint total-gradient check now passes on shifted Q1/SIMP and Q2/RAMP meshes (relative directional errors 1.07e−9 and 3.28e−7); broader meshes and optimizer-level response coverage remain open. A stationary weighted-sum multi-load case and one stationary stress-constrained case now have independent NAND checks. Per-load two-state operator Jacobian finite differences and transpose identities and packed optimizer callback checks pass for distinct named loads. Multi-start behavior, broader configurations, and scale qualification remain open. See [the derivative report](benchmarks/elasticity-sand-jacobian-actions.md).

**Latest SAND active-set and BFGS restart results (Dec 12, 2026).** Per-iteration SQP diagnostics exposed repeated insertion of a predicted inequality row: the elasticity stress pilot had grown to 123 active rows although only volume and stress were configured. Duplicate rows are now rejected, and a scale-relative BFGS curvature floor remains active. A controlled 1e8 Hessian-entry restart resets the stress pilot four times and closes its KKT gate after 1,679 updates: stationarity 7.679e−7, stress residual 2.00e−8, and PDE residual 1.60e−15. The no-restart baseline stopped after 2,000 updates at stationarity 3.525e−3 with a 1.186e16 peak Hessian entry. The restart run uses 122 variables, 90 equalities, maximum KKT dimension 222, 3,582 QP solves, and a 1,060,256-byte selected dense numeric payload. The corrected heat control converges at update 411 with compliance 10.3868 and stationarity 9.70e−7. See [the heat report](benchmarks/sand-heat-feasibility-restoration.md) and [the stress pilot comparison](benchmarks/sand-elasticity-ks-stress-constraint.md).

**Latest elasticity SAND stress-constraint increment (Dec 12, 2026).** The 8×4 Q1 plane-strain SAND_SQP case now accepts one KS maximum von Mises inequality with volume. A magnitude-triggered BFGS restart at 1e8 produces a feasible and stationary result after 1,679 updates: stress 1.75000003494 (normalized residual 2.00e−8), volume 0.399999999999714, PDE residual 1.60e−15, projected stationarity 7.679e−7, and independent NAND stress/compliance gaps of 3.30e−15/2.52e−15 relative. Four restarts occurred at iterations 46, 50, 60, and 73. The no-restart baseline remains archived; it stopped at 2,000 updates with stationarity 3.525e−3 and compliance 9.664616. The restart run reaches the KKT gate with a 2.13% higher final compliance, so multiple starts and topology quality remain open. The two-load weighted-sum case also stops feasible and stationary after 232 updates with per-load NAND compliance gaps of 2.07e−15 and 1.06e−14. See [the stress pilot comparison](benchmarks/sand-elasticity-ks-stress-constraint.md) and [the multi-load report](benchmarks/sand-elasticity-multiload.md).

**Latest elasticity SAND scale increment (Dec 13, 2026).** Fixed-budget Serial probes measured 8×8 and 16×8 meshes with one and two loads under a 4 GiB cap. The largest, 16×8 two-load probe uses 740 variables and 612 equality rows (max KKT 1,353), with a 38.79 MB selected dense payload estimate and 104,404 KiB peak RSS; its single update has PDE residual 5.04e−15 and independent NAND gap 6.85e−15. All probes stop at their small iteration caps, so they establish a measured dense envelope rather than convergence. The elasticity limits now admit 128 design cells, 320 state DoFs per load, and 768 combined variables. See [the scale-probe report](benchmarks/sand-elasticity-scale-probes.md).

**Latest elasticity SAND matrix-free increment (Dec 13, 2026).** Large-tier elasticity SAND now uses 12-pair L-BFGS with dynamic direct scaling, matrix-free GMRES, and a sparse UMFPACK factorization of the exact inverse-Hessian Schur matrix. Three 16×8 two-load starts now stop feasible and stationary: uniform/x-striped/y-striped reach updates 365/380/439 with compliance 3.512736/3.417823/3.420148 and stationarity 7.08e−7/6.80e−7/6.67e−7. Per-load PDE residuals stay below 9.9e−15 and independent NAND gaps below 7.5e−14; peak RSS ranges from 139 to 143 MiB. A matched direct sparse KKT run reaches the uniform limited-memory point at update 467. The x-striped result is close to and marginally below the full-BFGS sparse-restoration result (3.419329), while the uniform point is 2.7% higher. This same-mesh screen demonstrates start sensitivity; broader start families, objective quality, mesh refinement, and larger-tier resource qualification remain open. See [the archived run](docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-lbfgs-dynamic-scale-matrix-free-365/README.md) and [roadmap task 6.B.3](docs/plan.html#task-6-b-3).

**Latest elasticity SAND mesh-tier result (Dec 13, 2026).** The bounded-memory 2D elasticity SAND envelope admits 512 design cells, 1,122 Q1 state DoFs per load, and a 5,000-dimensional base optimizer system, supporting two-load 32×16. At 32×16, both x-striped and uniform Woodbury starts stop feasible and stationary: x stripes reaches compliance 3.795789 after 1,495 updates (stationarity 4.400e−7; wall 12:13.24; peak RSS 1,008,156 KiB), and uniform reaches 3.509122 after 1,598 updates (7.972e−7; 13:05.82; 1,057,412 KiB). Their independent per-load NAND gaps are ≤1.77e−13 and ≤1.43e−13, and PDE residuals are ≤1.85e−14 and ≤1.32e−14. They find different stationary designs at one resolution. The same x-striped start reaches compliance 3.417823 on 16×8 and 3.389446 on 24×12, so the sequence is not monotone. All use identity density mapping and zero filter radius: these are fixed-start resolution, initialization, and resource screens, not mesh convergence. A fixed physical length scale and coarse/fine reanalysis remain needed. At 24×12 the Woodbury uniform/x/y starts also pass stationarity at compliances 3.544433/3.389446/3.348989. See the [32×16 x-striped record](docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-x-stripes-woodbury-stationary-1495/README.md), [32×16 uniform record](docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-uniform-woodbury-stationary-1598/README.md), [16×8 matched Woodbury baseline](docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-lbfgs-x-stripes-matrix-free-380/README.md), and [KKT factorization report](benchmarks/sand-elasticity-kkt-factorization.md).

**Latest Stage 7 fixed-domain optimization increment (Dec 14, 2026).** The sampled ellipse now has a full-space cut-heat SAND pilot using the assembled sparse state Jacobian and per-cell SIMP stiffness derivatives. With 190 active cells, 223 state DoFs, exact cut-area filter weights at radius 0.16, and a 0.40 volume limit, two SQP updates lower thermal compliance from 6.13570 to 6.09564; volume is 0.40000 and the independently reassembled PDE residual is 7.77e−16. The pilot stops at its update cap. Centered finite differences also pass for the unfiltered and filter-transpose compliance and volume gradients on interior and cut-cell variables. The planned nested density-optimization comparison, general boundary/source case options, elasticity case loading, cut-elasticity conditioning/optimization, and convergence study remain open; fixed-density conformal heat and manufactured cut-elasticity checks are now available. See [the implementation](Models/ImplicitHeatSAND2D.cc), [the fixture test](tests/test_implicit_heat2d.cc), [the measured report](benchmarks/implicit-heat-circle-cut-fixture.md), and [Stage 7.B](docs/plan.html#task-7-b-1).

**Stage 7 sampled cut-heat fixture (Dec 13, 2026).** The Q1 validation solver consumes caller-supplied row-major sampled fields, verifies deal.II and preview classifications, and selects embedded and exterior Dirichlet conditions by tag. An off-center ellipse solves with L2 error 1.79083e−3 and heat-balance error 2.52e−13. A 12-case mesh/placement screen spans 16²–48² grids and minimum represented cut fraction 5.80e−6; residuals remain below 1.1e−12, heat-balance errors below 1.4e−12, and CG counts at or below 25. A clipped circle selects tag 10 on `x_min`, measures 0.989891 units, balances heat to 1.62e−12, and changes response when left unselected. See [the fixture report](benchmarks/implicit-heat-circle-cut-fixture.md) and [Stage 7](docs/plan.html#stage-7).

**Stage 7 implicit-domain descriptor (Dec 13, 2026).** `Geometry/CutCellDomain2D.hpp` assembles row-major retained background-cell indices, a reversible active-index map, a dedicated implicit-interface tag, and a globally stitched segment graph with component/closure diagnostics. It rejects ambiguous or unresolved cuts before producing the map. The analytic sampled-circle check verifies active-area and perimeter estimates, a single closed interface component, zero nonmanifold vertices, and tag/index consistency. The descriptor is connected to the Q1 heat fixture for active FE cells and cut-volume/immersed-boundary integration. The solver separately assigns deal.II tags to exterior box sides and handles selected clipped portions with nonmatching Nitsche quadrature; the geometry descriptor itself still lacks exterior-edge metadata. See [the descriptor](Geometry/CutCellDomain2D.hpp) and [Stage 7](docs/plan.html#stage-7).

**Stage 7 sampled heat boundary values (Dec 14, 2026).** Case files now accept positive scalar or row-major nodal source data and finite prescribed temperatures on selected clipped box-face tags in the fixed-density sampled heat reference. Tag 10 at temperature 1.0 changes compliance from 13.5106041 to 15.3945293 while retaining the 0.9898915 selected measure; source 2.0 gives compliance 3.3776510 (one quarter of source 4.0), heat-balance error is 1.51e−13 and algebraic residual is 7.42e−13. A constant-2 source map matches the scalar-2 response; a varying 0.25/4.0 source field gives generated heat 2.8636261, compliance 1.2224915, heat balance 1.09e−15, and residual 4.21e−14. A centered density finite difference on an exterior cut cell checks the compliance derivative with both varying source data and nonzero boundary temperature, using an adjoint solve for inhomogeneous data. Per-tag row-major boundary temperature maps are also supported and staged; a y-varying tag-10 field gives compliance 14.4525667 with measure 0.9898915, heat balance 6.66e−14, and residual 1.75e−13. This remains fixed-density analysis; sampled optimization, multiple embedded tags, and elasticity case loading remain open. See [the case report](benchmarks/implicit-heat-reference-case.md) and [Stage 7.A.3](docs/plan.html#task-7-a-3).

**Stage 7 cut-cell runtime validation (Dec 13, 2026).** Added `test_cut_cell2d` with analytic checks for full-cell and strict-cut classifications, interface endpoints/length/orientation, two-point quadrature weights and normals, sampled inside-area estimates, positive field-scale invariance, sign-reversal normals, isolated nodal/zero-edge contacts, both bilinear saddle signs and diagonal pairings, near-zero saddle ambiguity, and invalid queries. The focused `implicit_circle2d`, `sampled_level_set2d`, and `cut_cell2d` CTests pass. These checks cover local geometry preview; tagged clipped-face conditions are covered by the separate heat fixture. Sampled fixed-density heat now runs through a case file. General boundary/source maps, heat optimization, elasticity case loading, and cut-elasticity conditioning/optimization remain open; one manufactured fixed-domain cut-elasticity check is available. See [Stage 7](docs/plan.html#stage-7) and [the cut-cell test](tests/test_cut_cell2d.cc).

**Latest SAND preconditioner review (Dec 14, 2026).** The matrix-free large-tier KKT path already uses the exact Schur operator for its limited-memory inverse Hessian, assembled as a sparse base plus a bounded-rank Woodbury correction; the matched 24×12 report records a large speedup from this path. The later diagonal-equilibration/refinement probe leaves GMRES counts unchanged and increases QP time and peak memory, so that alternative was discarded. The archived 32×16 filtered failure and warm-start trajectory still lack per-QP KKT iteration histories. A separate QP30 capture from a fresh 20-update-cap uniform-start run now shows two-iteration convergence for Woodbury and explicit exact Schur, versus 11,093 total iterations for diagonal Schur; it does not identify the late failed QP or diagnose its fallback behavior. Per-QP records now include total constraint-row count alongside low-rank Schur fallback count, making active-set growth comparable with GMRES work. Terminal KKT failures now report accumulated GMRES iterations, restarts, matvecs, the last true relative residual, Schur setup/apply time, and low-rank exact-factor fallbacks across regularization retries. A fresh bounded QP30 replay now confirms the Woodbury path at one early-to-middle state; it does not replace a capture of the failed late-state system. No longer continuation was run, and no alternative preconditioner is justified. Keep the optimizer stopped and retain the current preconditioner; a further comparison needs per-QP diagnostics from a separately bounded replay. See [the probe archive](docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-warmcoarse-equilibrated-20update-probe/README.md), [the KKT report](benchmarks/sand-elasticity-kkt-factorization.md), and [Stage 6.B.4](docs/plan.html#task-6-b-4).

**Latest SAND KKT instrumentation increment (Dec 13, 2026).** Each matrix-free SQP QP now records GMRES iterations/restarts/matvecs, regularization retries, verified true KKT residual, and Schur setup/apply time in the optimization summary. A focused dense-equality SQP integration test passes, and the serialized app build succeeds. No optimizer run was started, so this adds instrumentation rather than a performance result or preconditioner change. The archived warm-start trace has mean active bounds 10.9 at updates 0–99 and about 138 after update 1900; KKT regularization is nonzero at only two updates, and there are 48 Hessian resets overall. It lacks per-QP GMRES counts, so it cannot assign the 11.3-iteration average to these factors. Use the new trace on a bounded filtered trajectory before selecting a method. See [Stage 6.B.4](docs/plan.html#task-6-b-4).

**Latest filtered SAND preconditioner probe (Dec 13, 2026).** A matched 32×16 two-load, 20-update comparison tested symmetric diagonal equilibration of the sparse Schur factor plus guarded residual refinement. Both variants completed 19 accepted updates with 64 QP solves, 128 GMRES iterations, zero recovered failures, and similar maximum true KKT residuals (2.03e−10 unscaled; 2.30e−10 equilibrated). The attempted change increased QP time from 58.46 s to 71.99 s and peak RSS from 253,448 to 295,768 KiB, so it was discarded. This early trajectory does not explain the 11.3-iteration mean over the separate 2,399-update run. Next, inspect late-trajectory Schur conditioning and factorization costs before selecting another preconditioner; fixed-scale convergence remains open. See the [matched comparison archive](docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-warmcoarse-equilibrated-20update-probe/README.md) and [Stage 6.B.4](docs/plan.html#task-6-b-4).

**Latest elasticity SAND fixed-scale filter increment (Dec 13, 2026).** The two-load SAND path supports a physical-radius density map with sparse PDE Jacobian and volume-gradient chain rules; radius zero preserves the identity map. Bound multiplier diagnostics isolated the previous filtered SQP floor to an upper-bound multiplier. Allowing a selected bound to leave the active set when its multiplier is negative resolves the floor: a uniform 16×8 run at physical radius 0.1875 stops feasible and stationary after 673 updates (compliance 7.140652, stationarity 8.535e−7, zero bound-dual violation, PDE residual ≤5.83e−15, independent NAND gap 3.62e−14, wall 1:28.17, peak RSS 83,720 KiB). The matched uniform 32×16 run at the same physical radius exited before producing an optimization checkpoint: matrix-free KKT GMRES hit 10,000 iterations at relative residual 1.02e−4 after regularization retries (2:29:20 wall, 931,264 KiB peak RSS). This cold-start attempt is a linear-solver failure, not a design result. A coarse-seeded warm-start at the same physical radius completed 2,399 updates but stopped at its iteration limit: compliance 7.716703, volume 0.4000000002, projected stationarity 0.918587, PDE residual ≤9.31e−15, independent per-load NAND gaps ≤2.04e−14, wall 5:07:22, and peak RSS 866,808 KiB. The 9,599 QP solves included 48 BFGS magnitude resets and two recovered KKT linear failures. It is feasible and independently reanalyzed, but not stationary, so fixed-scale coarse/fine convergence remains open. See the [warm-start run record](docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-warmcoarse-filter01875-2400/README.md) and [cold-start GMRES diagnostic](docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-filter01875-uniform-kkt-gmres-failure-2400/README.md). Larger-radius and alternate-start line-search failures remain archived diagnostics. See the [stationary coarse record](docs/assets/data/sand-elasticity-matrix-free/16x8-two-load-filter01875-uniform-stationary-673/README.md) and the [filter/dual diagnostics](benchmarks/sand-elasticity-kkt-factorization.md#fixed-physical-filter-first-stationary-rung).

**Latest elasticity SAND sparse-state increment (Dec 13, 2026).** Initial equilibrium and feasibility-restoration systems now use the directly assembled sparse state Jacobian, reusing one UMFPACK factorization across load right-hand sides. The 16×8 two-load uniform start reaches feasible-and-stationary status at update 785 (compliance 3.419329, stationarity 7.538e−7, peak RSS 147,420 KiB); both 8×4 single- and multi-load controls pass stationarity. The trajectory differs from the earlier sparse-row run, so no history parity is claimed. The full BFGS Hessian remains dense. See [the updated report](benchmarks/sand-elasticity-kkt-factorization.md).

**Latest elasticity SAND sparse-Jacobian increment (Dec 13, 2026).** The Q1 residual Jacobian now assembles directly from cell contributions into sorted sparse rows and remains sparse through equality scaling, active-set operations, and UMFPACK KKT assembly. Focused sparse-row, callback finite-difference, and KKT checks pass. The 16×8 two-load 100-update probe matches its archived sparse trajectory exactly while cutting Jacobian assembly from 1.18 s to 0.066 s, wall time from 36.48 s to 32.01 s, and peak RSS from 183,760 to 144,668 KiB. Full BFGS storage remains; this probe stops at its update cap. See [Stage 6.B.3](docs/plan.html#task-6-b-3) and the [matched sparse-row report](benchmarks/sand-elasticity-kkt-factorization.md).

**Latest elasticity SAND KKT factorization increment (Dec 13, 2026).** A production-only sparse UMFPACK backend now sits behind the equality-SQP KKT solve callback for base KKT dimensions above 1,000. On the matched 16×8 two-load uniform-start run it reaches feasible-and-stationary status after 859 updates, with compliance 3.39184 and stationarity 4.209e−7. Against the dense reference, total runtime falls from 35:29.57 to 7:31.86 and QP time from 2,086.96 to 416.54 s, while peak RSS rises from 110,204 to 190,536 KiB. The original sparse factorization comparison used a dense KKT assembly and differed from the dense run at 100 updates. A follow-on sparse-row implementation now assembles constraint and KKT blocks directly; a matched 100-update trajectory and the 859-update stationarity stop are reproduced with lower Jacobian time and memory. The full BFGS Hessian remains dense, so common-large-tier qualification remains open. See [the KKT factorization report](benchmarks/sand-elasticity-kkt-factorization.md).

**Latest elasticity SAND globalization increment (Dec 13, 2026).** A controlled 16×8 single-load run with 0.25 packed-coordinate radius and 1e6 BFGS reset threshold reaches feasible-and-stationary status after 450 updates: compliance 3.16242, stationarity 4.735e−7, PDE residual 9.10e−15, and independent NAND gap 8.14e−14; peak RSS is 77,060 KiB. With the same radius and threshold 1e8, the run stalled at stationarity 1.30e−3 and then failed line search at update 1,714. The lower threshold fails to converge on the matched 8×4 single-load control (stationarity 2.15e−2 at the cap), so the implementation applies it only at 400 or more packed variables; smaller runs and the stress-constrained pilot retain 1e8. The 0.25 radius also improves the matched 8×4 single- and two-load runs to stationary stops at updates 80 and 93. This is first convergence evidence at 16×8 single load, not mesh convergence or a common large tier. The uniform-start 16×8 two-load run reaches stationarity 4.958e−6 after 999 updates, just above the 1e−6 gate. A same-grid warm start from its final density recomputes both states and stops feasible and stationary after one update at 9.653e−7; per-load NAND gaps are 8.10e−14 and 1.56e−15, peak RSS 110,308 KiB. This closes a warm-start stationarity check, not uniform-start robustness or mesh convergence. See [the globalization report](benchmarks/sand-elasticity-trust-radius.md).

**Latest elasticity SAND initial-design screen (Dec 12, 2026).** The optimizer accepts structured feasible starting densities for generated 2D plane-strain elasticity. Two nonuniform 8×4 starts (x- and y-stripes, each mean 0.4 and range 0.3–0.5) both reach feasible-and-stationary stops on weighted two-load compliance at 6.806268 and 6.969353; per-load NAND gaps are ≤2.90e−14. On the stress-constrained pilot, x-stripes reaches the 2,000-update cap at stationarity 8.17e−3, while y-stripes fails line search with normalized stress residual 0.122 and stationarity 5.039e3. Only the uniform stress start passes stationarity. Multi-start robustness remains open. See [the multi-start report](benchmarks/sand-elasticity-multistart.md).

**Latest elasticity SAND multi-load increment (Dec 12, 2026).** The 8×4 Q1 plane-strain two-load run reaches feasible and stationary status after 232 updates: weighted compliance 21.071197→7.071873, volume 0.4, stationarity 2.7432e−7, and per-load PDE residuals 1.62e−15/1.12e−15. Independent NAND final compliance gaps are 2.07e−15 and 1.06e−14 relative per load (6.28e−15 weighted). The run uses 212 variables, 180 equality rows, maximum KKT dimension 403, and 7.66 s optimization-call time. Multi-start behavior, broader configurations, and scale qualification remain open; per-load operator derivatives and packed optimizer callback checks now pass for two named loads. Multi-load KS stress remains unsupported pending an aggregation definition. See [the full run report](benchmarks/sand-elasticity-multiload.md).

**Latest elasticity SAND response-reference increment (Dec 12, 2026).** The 8×4 plane-strain SAND_SQP cantilever's final density now passes through the assembled deal.II/NAND fixed-density solver. On 90 state DoFs, NAND compliance is 5.8319997935855978 versus 5.8319997935858501 from SAND, a 4.33e−14 relative gap; the recomputed free-row residual is zero and the solver reports a 3.25e−14 relative true residual. This closes a coarse fixed-discrete-response check, not mesh convergence or scale qualification. Elasticity SAND state/design Jacobian checks now cover two displacement states on each of two meshes; the two-load weighted-sum case now stops feasible and stationary after 232 updates and matches per-load NAND compliance within 1.1e−14 relative; per-load operator derivatives and packed optimizer callback checks now pass for two named loads; multi-start behavior remains open. See [the comparison report](benchmarks/sand-elasticity-independent-nand-reanalysis.md) and [Stage 6.B.2](docs/plan.html#task-6-b-2).

**Latest maximum-temperature response increment (Dec 12, 2026).** A quadrature-sampled, conservative KS maximum-temperature response and adjoint now work for heat MMA/NAND constraints in 2D and 3D. Centered finite-difference derivative checks pass on Serial and CUDA design backends; small 2D/3D constrained optimization checks meet the existing volume and response-residual gates. Case validation and CLI forwarding cover positive finite KS parameters, including imported Gmsh heat meshes. Constrained MMA now normalizes objective-gradient magnitude before constructing its dual subproblem and reports multiplier/residual scales on failures; an extreme-gradient Serial/CUDA regression passes. The KS value bounds only the sampled quadrature maximum. See [the KS response report](benchmarks/heat-ks-maximum-temperature.md).

**Latest L-shaped KS continuation increment (Dec 12, 2026).** A 32×32 imported L-shaped heat case (768 active Q1 cells, 833 state DoFs) now completes 20 feasibility-gated 40-update MMA stages by warm-starting each from the previous raw design. For an explicitly internal central-region adaptation with normalized bounds [0.25,0.75]² and KS parameter ρ=2, the sampled response falls from 300.833847 K to 273.758801 K (91% of baseline) at volume 0.29999151. The normalized constraint residual is −5.86e−15; the maximum relative true linear residual is 8.56e−14. A matched CUDA-design-backend replay differs by at most 9.50e−10 in objective history and 1.12e−9 in raw density. This raw-design warm start does not restore MMA multipliers or asymptotes. A coarse 0.99→0.97 cap jump, direct 0.90 and 0.905 caps still fail move-bound or dual-feasibility checks. Every successful stage stops at its 40-update limit; KKT, independent refined-quadrature, and literature-reproduction gates remain open. See [the continuation report](benchmarks/heat-l-shaped-ks-continuation.md).

**Latest L-shaped independent-reference increment (Dec 12, 2026).** An independently assembled sparse Q1 model matches the frozen 32×32 continuation design's application KS response within 1.91e−8 K and all 768 conductivity sensitivities within 3.01e−12 absolute (relative L2 6.89e−14). Independent fixed-density Q1 solves on 64² and 128² transferred meshes give sampled maxima 276.266180 K and 276.644973 K; the final rung changes 0.137%. At 128², relative heat imbalance is 7.41e−13 and the maximum free residual is 1.23e−12. This verifies response/derivative implementation and a frozen-field resolution trend, not optimizer KKT, reoptimized mesh convergence, or literature reproduction. The app regression passes on Serial and CUDA design backends. See [the independent reference report](benchmarks/heat-l-shaped-ks-reference.md).

**Latest L-bracket optimization increment (Dec 12, 2026).** A dedicated model API runs Q1 plane-stress SIMP/MMA on the true-notch imported mesh, and `cases/l-bracket-40x40.json` completes the normal case-runner workflow on Serial and CUDA-design backends. Each 100-update run records 101 history rows, 1,024 active-cell densities, and explicit deal.II-indexed cell centers; compliance falls 988.4902→131.6171, active-domain volume ends at 0.40008, and residual is below 9.0e−13. Maximum absolute backend history differences in the archived pair are 1.21e−6 in compliance and 9.95e−10 in volume. `cases/l-bracket-40x40-realization.json` maps those values to the sparse true-notch grid and exports a watertight STL while retaining named support/load cells; the 0.5 threshold keeps 429 cells and gives 0.268125 m² area. Direct sharp-solid reanalysis reports compliance 108.9832, 5.81e−4 m maximum displacement, and a +200 kN support reaction balancing the −200 kN load to 2.1e−12 relative error; all-solid response matches the independent 40×40 Gmsh reference. On the realized mask, assembled CG-Jacobi and CG-SSOR each match the direct compliance within 5.1e−11 absolute, with free residuals below 9.3e−11 and reaction-balance error below 3.4e−11. The CUDA-design run produces the same sharp-solid response as Serial; finite-element reanalysis remains CPU-side. The optimizer still stops at the iteration limit, not the design-change tolerance. Matrix-free sharp reanalysis, convergence, fixed-physical-filter 80×80/160×160 qualification, and mesh independence remain open. See the [L-bracket optimization report](benchmarks/l-bracket-optimization-smoke.md).

**Latest optimized 3D heat reference increment (Dec 12, 2026).** An independent NumPy/SciPy sparse Q1 solve now checks both the initial and archived optimized density for the 12³ volume-to-sink case. Thermal compliance agrees within 1.16e−14 and 6.23e−9 relative; the free residual is below 5.05e−14 and generated heat balances the full-face sink reaction within 1.10e−14. This is response evidence for a six-update internal adaptation, not optimizer convergence or a literature reproduction. Published setup matching and mesh-refined optimization evidence remain open. See the [optimized-density heat reference](benchmarks/heat-volume-to-sink-3d-optimized-reference.md).

**Latest optimized 3D reference increment (Dec 12, 2026).** An independent NumPy/SciPy sparse Q1 solve now reanalyzes the archived 16×16×32 centered-load cantilever density. Initial and final compliance agree with TO_D2 within 1.20e−12 and 8.44e−10 relative; exact patch force is −0.04, free residuals are below 9.82e−11, and force/moment balance errors are below 1.23e−13. This closes the optimized-field response check for this case, not the 15-update optimizer's convergence, a literature reproduction, or mesh convergence. Independent Q2 references and fixed-physical-filter h/p evidence remain open. See the [optimized-density reference report](benchmarks/3d-cantilever-optimized-reference.md).

**Optimized-field Q2 response check (Dec 12, 2026).** The archived Q1 16×16×32 cantilever density was conservatively averaged over aligned 2×2×2 blocks and checked on a 3D Q2 8×8×16 mesh (28,611 DoFs). Independent SciPy and TO_D2 compliance agree within 5.88e−13 relative; independent residual is 8.99e−11, force imbalance 3.10e−14, and moment imbalance 2.64e−13. CPU Serial and CUDA application outputs pass with matching histories. This is a modest fixed-field discretization check, not an optimized Q2 trajectory, convergence result, literature reproduction, or scale qualification. The Q2 case and independent check are registered in CTest when NumPy/SciPy are available. See [the optimized-field Q2 report](benchmarks/3d-cantilever-q2-optimized-reference.md).

**Latest 3D discretization increment (Dec 12, 2026).** The fixed-density 32-cube ladder now has equal-global-DoF matrix-free Q1 32³ / Q2 16³ pairs for elasticity and heat. Responses differ by 0.5477% at 107,811 elasticity DoFs and 0.0244% at 35,937 heat DoFs; all true residuals are below 1e−10. Sequential CPU runs stayed within the 4 GiB process cap; Q2 elasticity peaked at 74,816 KiB and took 115.60 s. These are fixed-density approximation comparisons, not optimized-design or convergence evidence. See [the 32-cube report](benchmarks/3d-q1-32cube-refinement.md).

**Latest Q2 refinement increment (Dec 12, 2026).** Fixed-density Q2 heat and elasticity now extend to 32³ under a 4 GiB process cap. The 274,625-DoF heat solve takes 29.81 s and has a 5.42e−11 true residual; its uniform-source/full-sink response matches a closed-form Q2-exact solution within 8.65e−16 relative and is unchanged from 16³ within 1e−12 percent. A CUDA Kokkos design-backend repeat matches CPU response within 1.73e−16 relative; the finite-element operator and state solve remain on CPU. The 823,875-DoF elasticity solve takes 29:46.74, peaks at 146,028 KiB, and has a 5.23e−11 residual after tightening the requested tolerance to 5e−11. The first 1e−10-tolerance attempt narrowly missed the recomputed residual gate and is archived as a near-miss. The matrix-free Q2 preflight now permits this measured 32³ rung; assembled iterative Q2 remains capped at 8,192 cells and direct Q2 at 1,024. These fixed-density runs extend discretization evidence, not optimized-topology or convergence qualification; larger Q2 remains unqualified. See [the Q2 refinement report](benchmarks/3d-q2-32cube-refinement.md).

**Latest matrix-free preconditioner increment (Dec 12, 2026).** A selectable geometric multigrid path now handles generated 2D Q1 matrix-free heat on the documented `nx=2*ny`, dyadic-`ny` grid family. A localized-sink, heterogeneous-conductivity direct-reference regression checks compliance, mean temperature, adjoint residual, and cell sensitivities on CPU and CUDA-design test modes. In a matched one-thread 512×256, 20-update comparison, geometric MG used 207 total CG iterations versus 23,037 with CG-Jacobi and finished in 23.43 s versus 478.47 s; maximum objective-history difference was 2.45e−9. Peak RSS rose from 133.2 MiB to 198.4 MiB. Both runs remain move-limited at the update cap, and 3D heat and arbitrary mesh families remain unsupported by this preconditioner. See the [matched geometric-MG report](benchmarks/heat-matrixfree-geometric-mg-512x256.md).

**Latest constrained-heat convergence increment (Dec 12, 2026).** The original-problem KKT estimate is now recorded for constrained 2D and 3D heat MMA/NAND runs. It fits nonnegative multipliers from final PDE objective, response, and volume gradients and projects stationarity onto the density box; it does not reuse MMA subproblem multipliers. The 8-update CPU/CUDA fixtures agree across backends. Normalized projected stationarity is 0.03127 in 2D and 0.08882 in 3D, above the 1e−4 threshold. A passive-region 3D case records 0.15128. A new 3D case combines a mean-temperature inequality and six passive cells; the 18 active design variables exercise active-domain volume scaling and response-gradient gathering, with CPU/CUDA KKT estimates matching. That response cap is feasible but inactive, and the KKT residual confirms this is not a convergence result. Directional response-derivative checks on passive-region fields and refined constrained meshes remain open. The selected BESO visual reference remains density-weighted filtered. See the [KKT report](benchmarks/constrained-heat-original-inequality-kkt.md) and [results gallery](docs/results.html#beso-filter-choice).

**Latest academic benchmark increment (Dec 12, 2026).** The 2D two-load cantilever now has a corrected independent Q1 plane-strain reference that integrates clipped traction segments and asserts the exact −0.2 resultant for each centered 20% patch. A 120×60 CPU native-matrix-free CG-Jacobi optimization with the same physical filter radius 0.15 reaches the 0.01 maximum-change stop in 129 updates; its independent final per-load/weighted response differs by at most 3.82e−10 relative. The run took 144.71 s and peaked at 108,508 KiB RSS under the 4 GiB cap. The previous 24×12 archive has been regenerated from the corrected application; it remains iteration-limited. This is a literature-inspired adaptation and a two-resolution numerical check, not a literature reproduction or a mesh-converged topology. See the [clipped-traction and refinement report](benchmarks/multiload-cantilever-reference-2d.md).
**Latest large optimizer screen (Dec 12, 2026).** Matched 20-update GCMMA and MMA heat runs cover 512×256 (131,841 optimization DoFs) with a two-field density filter, CG-Jacobi, SIMP p=3, and 40% target volume. The assembled/on-the-fly pairs preserve optimizer histories exactly; on-the-fly reduces peak RSS by 39.7% for GCMMA and 41.5% for MMA with observed wall increases of 1.3% and 4.5%. A new matrix-free/on-the-fly pair matches assembled objective histories within 1.57e−9, with volume differences below 1.6e−14 and matching solve counts. Matrix-free reduces peak RSS a further 8.4%/9.7%, but takes 6.83×/14.83× longer on these runs. Both methods remain at the 0.1 move limit; GCMMA's maximum residual is slightly above its requested 5e−9 tolerance, within the configured 1e−8 gate. Generic matrix-free heat also supports a separately selectable geometric-MG preconditioner under its documented 2D Q1 generated-grid contract; native CGMG remains the distinct elasticity solver choice. These fixed-budget CPU results establish operator availability and numerical agreement, not convergence or general performance qualification. Broaden heat MG mesh and response coverage, then assess convergence and 3D heat support. See the [matrix-free comparison](benchmarks/gcmma-mma-heat-matrix-free-20-update.md), [filter-storage report](benchmarks/gcmma-mma-heat-filter-storage-20-update.md), and [20-update comparison](benchmarks/gcmma-heat-512x256-20-update.md).

**Latest solid-realization increment (Dec 12, 2026).** The filtered 60×20 full-domain MBB adaptation now thresholds to a watertight, single-component 602-cell STL with all three support/load anchors retained. CPU Serial and CUDA integration checks include solid-only reanalysis (1,570 DoFs; free residual 1.15e−13; force imbalance 4.97e−13). The independent Q1 density reference still matches within 4.85e−9. The density-weighted filter remains enabled. This is an internal adaptation, not mesh convergence or a literature reproduction; Stage 8.B.3 still needs a cited convention and fixed-physical-filter mesh ladder. See [the results gallery](docs/results.html#full-mbb-independent-reference).

**Latest BESO increment (Dec 12, 2026).** The assembled-Q1 Woodbury finite-variation diagnostic now matches direct candidate reanalysis on a 256×128 cantilever: 16 held-out legal swaps have 100% sign/rank agreement, zero top-candidate regret, and maximum CPU error 9.68e−13. CPU and CUDA design-kernel runs select identical candidates; the diagnostic history is byte-identical to the filtered baseline. The density-weighted filter and ordinary BESO move ranking remain unchanged. This is estimator evidence only: the 120-update design is still move-bound and its p90 member-width proxy is 31 cells. Keep estimator-guided moves and BESO quality qualification open. See [the 256×128 report](benchmarks/beso-woodbury-256x128.md).

**Latest response-constraint increment (Dec 12, 2026).** The 2D NAND cantilever displacement-projection inequality now uses exact clipped-face traction integration for the requested centered 20% load patch; the resultant is −0.2 even when the patch cuts cell rows. The Q1 16×8 MMA case retains the density-weighted two-field filter and its transpose for the adjoint gradient. CPU and CUDA-design runs complete 12 updates and agree within backend tolerance: compliance 21.2716→8.2821 and projection 75.4253→29.6619 under a bound of 60. An independent Q1 plane-strain solve agrees within 2.9e−8 relative on the final Float32 field. The directional finite-difference check passes on both backends, and the solve trace records the adjoint. The former 25% whole-row load data is archived as superseded. A bound of 50 still fails the constrained-MMA feasibility/complementarity gate; recovery for tighter or infeasible cases remains open. See the [response-constraint report](benchmarks/displacement-constraint-cantilever-2d.md) and [independent load reference](benchmarks/displacement-constraint-reference.md).

The worktree contains a configurable conformal NAND path for elasticity and heat in 2D and 3D, with OC volume updates, MMA updates for volume plus a heat mean-temperature bound, and classic plus connected BESO binary updates for supported single-volume cases with identity or one-field sensitivity mapping and linear material interpolation, selectable design-density lower bounds, elasticity stiffness floors, assembled references, a legacy host FEValues matrix-free path, and native deal.II MatrixFree CPU elasticity for 2D cantilevers. Kokkos Serial/CUDA currently covers portable design kernels; finite-element operators, assembly, state solves, and solid reanalysis remain CPU-side. Identity/no-filter, one-field sensitivity, two-field density, and three-field projected mappings are selectable in 2D/3D; identity passes through density and gradient values exactly. Projection, robust projection, and three regularizers have case inputs and model tests. **Stage 1 end-to-end acceptance passed.** the 80×40 plane-strain cantilever density-to-solid workflow passed CPU and CUDA-design-kernel acceptance, solid reanalysis, and geometry/output checks. **Stage 2 is underway:** the 16×16×32 centered-load CPU reference completed 15 iterations; 64×32×32 CPU elasticity and 40³ CPU heat each completed 20-iteration assembled/matrix-free CG-Jacobi comparisons. A Q2 directional compliance gradient check in 3D passes on CPU Serial and CUDA. Generic FEValues matrix-free Q2 now passes CPU/CUDA optimization, output, backend-parity, and assembled-operator comparisons for heat and cantilever elasticity in 2D and 3D; the four smoke-case objective differences are at most 6.03e-11, with identical final density cells. Native deal.II `matrix_free_cpu` remains Q1-only; these small fixed-budget cases do not establish convergence or scale performance. The 512×256 elasticity baseline has a 20-iteration assembled CG-SSOR run and a distinct native `matrix_free_cpu` + CGMG run. The CGMG run completed 20 iterations in 2:08.82 wall time (128.29 s user, 574,536 KiB peak RSS), reducing compliance from 22.387255632983699 to 3.1976912744151336 at volume 0.4. Both 512×256 designs hit the 0.1 move limit, so they are fixed-budget scale baselines, not converged designs. The matched legacy matrix-free CG-Jacobi probe still fails at its 1,500-iteration cap (residual 0.00814235). Small 8×4 comparisons pass assembled parity for native CG-Jacobi and CGMG, with maximum compliance-history differences of 7.47e-12 and 4.52e-11, respectively. The archived 512×256 SSOR and CGMG histories differ by at most 8.30e-9 in compliance. Matching the final density cells by physical location gives a maximum absolute difference of 1.1921e-7 and RMS of 1.1042e-8 in the exported Float32 fields. A new 80×80 square, fixed-uniform-source heat case uses a finite centered 5% isothermal edge sink and thermal-compliance objective; it is an inspired adaptation of Dirker–Meyer, not a reproduction, because its source, objective, and FE/SIMP discretization differ. It completed 20 iterations at volume 0.1 (556.251→33.657 thermal compliance; gray fraction 0.270313; 6.22 s wall; 286,904 KiB peak RSS). A separate full-density Q1/Q2 response ladder now spans Q1 40²–160² and Q2 20²–80², with three equal-DoF pairs and archived direct-solver residual/resource traces; the finest successive responses still move 1.40% and 0.89%. A matched optimized half-MBB pair compares Q1 and Q2 on the same 60×20 density grid and reaches the 0.01 change stop; Q2 compliance is 3.57% higher. The Q1-design half-MBB thresholded solid now runs through the case runner, exports a watertight STL, and passes Q1 and Q2 plane-stress reanalysis on the same 606-cell mask. Q1 uses 1,614 solid DoFs and returns compliance 198.887154; Q2 uses 5,664 DoFs and returns 210.284779. Both residuals are below 8.7e-12 and force imbalance below 9.4e-11. One uniform refinement gives Q1/Q2 compliances 206.976484/214.302444 on 5,664/21,036 DoFs; an independent sparse Q2 response also validates the optimized Q2 field within 2.62e-10 relative, while a deeper solid ladder, broader Q2 mesh evidence, and a published Q2 reference remain open. **Stage 3 is underway:** standalone 3D structured-VTU reading, whole-voxel surface extraction, and versioned realization records pass synthetic geometry checks. The case runner now integrates 3D voxel export, normalized face attachments, an STL, and a hash-verified `[z][y][x]` binary mask. A 16×16×32 CPU Serial matrix-free CG-Jacobi cantilever completed 15 iterations and exported a closed 3,560-voxel STL retaining the full clamp face and centered load patch. Its independent full-material 3D CG-Jacobi reanalysis used 15,168 DOFs and returned compliance 0.152140887, maximum displacement 3.28616, free residual 7.68e-11, and vertical force imbalance 1.52e-11. A separate role-enabled 16×16×32 elasticity run combines a 512-cell fixed-solid web, one keep-out cell, 7,679 active variables, and the centered 20% × 20% load on CPU Serial and CUDA design kernels. Both 15-update histories agree within tolerance; compliance falls 0.835811→0.138465 at active volume 0.4. Threshold 0.48 yields a validated 3,915-voxel whole-cell STL with clamp preservation. It is move/iteration limited. Independent 3D CG-Jacobi reanalysis of the 3,915-voxel STL uses 16,644 DoFs and returns compliance 0.105878, residual 7.12e-11, and force imbalance 2.70e-11; see `benchmarks/domain-regions-elasticity-16x16x32.md`. The geometry and equilibrium checks pass, while optimizer convergence and mesh-independent topology remain open. A first 3D heat-realization acceptance case now retains the full x_min cold sink and performs an independent solid-only solve on a 12×12×12 case; generated heat and sink heat rate agree to 5.6e-17 relative imbalance. This six-iteration smoke case is not converged. An 80×80 2D uniform-source/center-sink heat realization now runs on CPU Serial and CUDA, retains 374 cells and preserves the sink, and passes independent solid-only reanalysis (relative heat imbalance 1.18e-16) plus CPU/CUDA history parity. It is a 20-iteration integration result, not a converged design; broader source/sink semantics and larger qualification remain open. See the [heat realization case](cases/heat-volume-to-sink-3d-realization.json) and [recorded reanalysis](docs/assets/data/heat-volume-to-sink-3d-realization/run.json). See also the [refined realization case](cases/elasticity-cantilever-16x16x32-realization.json), [run summary](docs/assets/data/elasticity-cantilever-16x16x32-realization/run.json), and [website cutaway](docs/results.html#voxel-realization-16x16x32). Stage 4 supports named weighted vertical-traction cases for 2D and 3D elasticity cantilevers and weighted-sum or worst-case aggregation for additive heat-source cases in 2D and 3D volume-to-sink problems. Heat state solves run sequentially against a shared conductivity field; each case may override the shared top-level x_min sink patch, and cases without an override inherit it. Per-case thermal compliances are reported. Worst-case uses the maximum response and its active-case sensitivity, with declaration-order tie breaking. Heat-case weights remain positive and normalized in the schema but are ignored by worst-case aggregation. CPU/CUDA objective histories and density fields match, and directional finite-difference checks cover both heat aggregations on Serial and CUDA. These small fixed-budget integrations are not converged academic results. Case-specific x_min sink patches are supported in heat load cases with shared-sink fallback. A verified 2D generated-rectangle geometry slice now also supports `mesh.origin: [x,y]` (default `[0,0]`) and variable positive extents for elasticity cantilevers and `volume_to_sink` heat. Normalized boundary, load, sink, source, and response regions map through the physical rectangle; filtering and volume scaling use its physical size (including the heat volume-fraction normalization fix), and density VTU, realization profile/STL, and solid-only reanalysis preserve the geometry. CPU Serial and CUDA app integrations each completed three updates for both physics, with matching density, profile, and STL artifacts and passing history/artifact parity. These short tests verify the geometry path, not academic benchmark quality or convergence. Half-MBB, `uniform_square_center_sink`, and all 3D cases still require canonical geometry; imported and general geometry remain future work. Broader boundary conditions and per-response constraints remain open. Stage 2 remains open for convergence studies beyond fixed iteration budgets, broader solver and option comparisons, and wider physics/dimension coverage. The 2D Q1 matrix-free heat geometric-MG path now has one matched 512×256 scale comparison; general mesh-independent behavior and 3D heat support remain unqualified. Both assembled and matrix-free 64×32×32 elasticity traces are archived. The current 28-case small-mesh matrix passes all 28 CPU Serial runs and 26 CUDA-compatible runs, with 26 CPU/CUDA parity checks and two expected Serial-only MatrixFree skips. It completed in 32.1 s under an 8 GiB per-application cap. Four new cases select on-the-fly filter storage across elasticity and heat in 2D and 3D; their exported Float32 density fields match the CSR references exactly and objective-history differences are at most 2.274e-12. These checks verify wiring and parity, not the academic reference suite. See [`docs/assets/data/optimization-case-option-matrix-28/`](docs/assets/data/optimization-case-option-matrix-28/) for current outputs; the prior 24-case archive remains historical. Artifacts are saved under [`docs/assets/data/512x256-mg/`](docs/assets/data/512x256-mg/), [`docs/assets/data/heat-center-sink-80x80/`](docs/assets/data/heat-center-sink-80x80/), [`docs/assets/data/elasticity-matrixfree-cpu-parity/`](docs/assets/data/elasticity-matrixfree-cpu-parity/), [`docs/assets/data/elasticity-cantilever-512x256-largecpu/`](docs/assets/data/elasticity-cantilever-512x256-largecpu/), [`docs/assets/data/elasticity-cantilever-64x32x32-largecpu/`](docs/assets/data/elasticity-cantilever-64x32x32-largecpu/), and [`docs/assets/data/heat-volume-to-sink-3d-40cubed/`](docs/assets/data/heat-volume-to-sink-3d-40cubed/).

Uniform structured h-refinement is now selectable for generated 2D rectangles and 3D boxes via `mesh.refinement_level`; it doubles every active subdivision axis, records effective cell counts, and is guarded by solver/dimension-specific mesh caps. Small CPU/CUDA smoke runs cover elasticity and heat in both dimensions. Case-selectable Q2 works with assembled operators for 2D heat and elasticity (cantilever and half-MBB) and 3D volume-to-sink heat and cantilever elasticity. Q2 also supports the generic FEValues `matrix_free` operator for heat and cantilever elasticity in 2D and 3D; native deal.II `matrix_free_cpu` remains Q1-only, and half-MBB remains assembled-only. Q1 remains the default. Degree-aware quadrature, conservative mesh budgets, CPU/CUDA design-kernel parity, and assembled/matrix-free operator comparisons are covered by smoke cases. Local h-refinement, hp refinement, and conservative field/optimizer transfer remain planned.

**Latest implementation slice (Dec 12, 2026).** Named Gmsh physical cell groups now drive an imported 2D Q1 NAND heat optimization on regular uniform quadrilateral meshes. Design, fixed-solid, and keep-out roles are resolved before the solve; MSH 2.2, 4.0, and 4.1 layouts are parsed. The two-field density filter is enabled, and the 3×2 integration case completes four updates on Serial and CUDA with objective histories agreeing within 2.85e−14. This is importer and role-map integration evidence only; arbitrary unstructured meshes, other element shapes, nonuniform sources, material IDs, refinement transfer, and imported-mesh realization remain open. See the [imported heat role report](benchmarks/gmsh-heat-optimization-domain-regions.md). The density-weighted BESO sensitivity filter and move ranking also remain unchanged: the matched unfiltered result is visibly more branched and has worse realized compliance and perimeter. Improve connectivity, feature scale, and convergence while retaining this filtered baseline. See [the matched filter-choice report](benchmarks/beso-sensitivity-filter-choice.md) and the [256×128 BESO estimator report](benchmarks/beso-woodbury-256x128.md).

**Latest Stage 2.D.3 slice (Dec 11, 2026).** The planned clipped-face traction fix was already implemented in the 3D elasticity paths; the fixed-density Q1/Q2 ladders preserve a −0.0625 resultant across their mesh rungs. The half-MBB thresholded-solid ladder now reaches Q1 level 4 at 960×320 with 316,884 DoFs, compliance 218.4121, 1.69e−11 free residual, 1.30e−9 relative force imbalance, and 1,104,244 KiB peak RSS under a 4 GiB process cap. The 480×160 rung uses 80,868 DoFs and 301,620 KiB. Both reuse the exact same 606-cell mask and byte-identical STL as the coarser levels; successive Q1 response changes are 1.67% and 1.34%. These are fixed-density samples, not a convergence certificate. Q2 above level 2 remains rejected pending measured assembled-matrix memory. A 32×32×32 Q1 matrix-free rung now extends both 3D heat and elasticity ladders; successive response changes shrink to 0.073% for heat and 1.588% for elasticity. The Q1 heat solve uses 126,448 KiB and the elasticity solve 128,712 KiB under a 4 GiB cap. See the [refined-solid report](benchmarks/mbb-threshold-solid-60x20.md) and [32-cube report](benchmarks/3d-q1-32cube-refinement.md).

**Latest flexible-input slice (Dec 11, 2026).** Sampled heat source CSV inputs work on generated 2D rectangles and 3D boxes, including independent grids on separate heat load cases. A 3D file stacks y-by-x rows into z slabs separated by blank lines; the runner archives each per-case CSV and passes its copy to the matching load case. The single-source 2×2×2 case matches on Serial and CUDA to 1.1e−14. The two-source 4×4 CPU/CUDA integration preserved distinct responses (0.49058 and 1.21890 final), matched density fields exactly, and differed in objective history by at most 4.44e−16; its weighted sum fell from 1.17099 to 0.85474 after one update. This is input plumbing evidence, not convergence. See [the sampled-source report](benchmarks/sampled-heat-source-3d.md) and [the multi-load report](benchmarks/sampled-heat-load-cases.md).

**Latest implementation slice (Dec 10, 2026).** GCMMA is registered and selectable for narrow 2D NAND cases in both physics: SIMP cantilever compliance in elasticity and SIMP volume-to-sink thermal compliance in heat. Each conservativeness candidate is evaluated with the actual finite-element model and recorded in the solve trace; both accepted results meet the configured volume bound. Focused optimizer and case checks pass on Kokkos Serial and CUDA, including backend history parity. The heat smoke case reduced thermal compliance from 56.2379 to 24.4540 in four updates at volume fraction 0.4; this checks integration, not convergence or academic quality. Other responses, dimensions, filters, and constraints remain outside GCMMA's case contracts. A structured 2D heat SAND operator passes Q1/Q2 residual-equilibrium comparison against NAND and state/design Jacobian and transpose checks for SIMP/RAMP. It returns thermal-compliance state partials and normalized volume-constraint partials, checked against NAND and finite differences. The bounded 2D Q1 heat SAND_SQP pilot converges on the matched 8×4 heat case after active-inequality de-duplication: compliance 10.3868, volume 0.400000, PDE residual 1.72e-15, independent NAND state gap 5.33e-15, and projected stationarity 9.70e-7 at update 411 (`feasible_and_stationary`). This supersedes the earlier 10.1130 result, whose active set could accumulate duplicate inequality rows. A matched NAND/OC case stops on its 0.01 design-change tolerance at update 35 with compliance 11.1830, volume 0.400000, and maximum iterative true residual 1.58e-14. The SAND solve uses 77 optimization DoFs and 1.43 s optimization-call time (peak RSS not remeasured), versus 45 DoFs, 0.26 s, and 64,232 KiB for the archived NAND/OC run. This is a small integration comparison, not optimizer ranking or scale qualification. The dense, Serial-only SAND adapter remains capped at 128 design cells; elasticity, 3D, broader constraints/responses, and scale qualification remain open. Its 8×8 fixed-budget cost probe records 145 variables, KKT dimension 227, and a 1,234,232-byte selected dense-matrix payload, but stops far from stationary. Stage 7 now has a sampled 2D level-set case path for fixed-density heat analysis; broader case-driven geometry, boundary-condition, and optimizer integration remain open. The filtered BESO presentation remains the selected visual treatment; its algorithmic quality qualification is separate. A separate full-domain MBB-style adaptation has a top-center point load, pin/roller supports, reaction and free-residual checks, a one-update CPU/CUDA integration case, and archived artifacts; it remains a candidate adaptation, not a literature match. Stage 6 is in progress; Stage 7 remains open.

**Latest scale-output evidence (Dec 10, 2026).** The matched 40×40×40 matrix-free heat run with normal final-density output completed 20 updates in 154.05 seconds at 1,209,655,296 B peak RSS. Its final 64,000-cell VTU is archived, with no realization or solid reanalysis. Compared with the optimization-only baseline, all 21 history rows agree within 1.05e-13 objective, 5.00e-15 volume, and 8.98e-14 maximum-change differences; solver iteration counts match and maximum residual difference is 4.61e-15. See [the output-cadence report](benchmarks/heat-40cubed-output-cadence.md).

**Prior benchmark evidence (Dec 10, 2026; superseded archive).** The earlier 24×12 two-load report compared whole-cell-row loads and reported a −1/6 resultant. The application now integrates the exact clipped 20% patches, and the archived coarse run has been regenerated; use the current results in the [clipped-traction and refinement report](benchmarks/multiload-cantilever-reference-2d.md) and the [academic coverage crosswalk](benchmarks/academic-benchmark-coverage.md).

**Numerical reference already in place.** `cases/mbb-reference.json` matches the DTU 88-line code's density-filter branch (`ft=2`) at 60×20, volume fraction 0.5, penalty 3, zero design lower bound, stiffness floor `1e-9`, and 1.5-element filter radius. `benchmarks/top88_reference.py` is an independently assembled sparse Python reference. The recorded reference compliance is 218.8032 (127 iterations); TO_D2 reports 218.8005 (126 iterations), with volume fractions 0.499981 and 0.5. The end-to-end check gates compliance within 1%, volume within `3e-5`, and iteration count within one. The case uses a 500-iteration safety cap and vertically reflected but mechanically equivalent load/support locations. A refined 120×40 gate now holds the same 0.075 physical filter radius (3 element widths) and compares against an independently generated Top88 reference: compliance 219.260565 versus 219.258260, volume fractions 0.500000 versus 0.500004, and 386 versus 391 iterations. It stops at change 0.00870; the run took 28.03 s at 95,412,224 B peak RSS. The two-resolution gate allows at most five iteration difference on the refined mesh; this validates a second resolution, not full mesh-convergence or design-field equivalence. The 80×80 finite centered-sink square is an inspired adaptation, not a Dirker–Meyer reproduction: its source is fixed and uniform, its objective is thermal compliance, and its model uses FE/SIMP rather than the predecessor setup. A matched literature reproduction and the [99-line comparison](https://orbit.dtu.dk/en/publications/a-99-line-topology-optimization-code-written-in-matlab/) remain outstanding.

**Preconditioner timing diagnostic.** Current cantilever and heat solver traces include setup once per solver setup and cumulative time inside each solve's preconditioner `vmult` calls. The archived large traces predate these timing columns. The scale runner validates and aggregates these columns, while still accepting archived traces without timing fields. An 8×4, four-iteration 2D heat smoke case exercises the matrix-free CG-Jacobi path and reports five state solves, 8 iterations per solve, maximum recomputed relative residual 3.21e-15, summed setup time 1.743 μs, and summed apply time 3.836 μs. These microsecond values prove collection works; this tiny run is not useful for comparing preconditioners. See the [case, trace, and run summary](docs/assets/data/preconditioner-timing-smoke/).

| Foreseeable problem | Plan response |
| --- | --- |
| A converged density field can produce disconnected, nonmanifold, or mechanically unusable geometry. The previous MVP ended at VTU output. | Stage 1 requires a watertight solid, explicit preservation of supports and loads, and a solid-only solve. Record the physical consequences of thresholding and keep the density run reproducible. |
| Half-MBB now has a separate threshold-realization, STL, and plane-stress solid-reanalysis path that preserves its point load, left horizontal support, and upper-right roller. The Q1 60×20 path passes geometry, residual, and force-balance checks; Q1 and Q2 analyses cover the same mask at 60×20 and two refined levels (120×40 and 240×80), with Q1 extended to 480×160 and 960×320 under an explicit 4 GiB cap; an independent sparse Q2 response validates the optimized Q2 field; a standalone NumPy/SciPy SIMP/OC trajectory independently reproduces its response within 0.28%. Broader Q2 and published Q2 reference evidence remain open. | Add further realized-solid refinement and a published Q2 reference before closing the academic MBB gate. |
| Legacy cell-center selection can change finite traction patch footprints. The 3D cantilever path now uses exact clipped-face integration and reports the physical resultant; remaining 2D or imported-boundary cases still need review. | Keep exact patch-area/resultant checks in each mesh ladder; replace any remaining center-sampled traction path with clipped integration or a mesh-independent projection. |
| The 3D cantilever traction implementation, reanalysis checks, and realization tags must agree on a finite physical patch, including partial boundary cells. | **Resolved for the generated 3D cantilever:** assembled and matrix-free paths integrate clipped face intersections; solid reanalysis verifies the exact resultant; support/load attachments use positive-area overlap. Keep the same contract in future imported and non-box geometry paths. |
| Accuracy and optimized topology can depend on the analysis mesh size and finite-element order. Refining only the PDE mesh can also make the design filter inconsistent with its physical length scale. | Uniform structured h-refinement is selectable for generated 2D/3D meshes with memory-aware cell caps; it is a smoke-tested refinement ladder, not adaptive mesh refinement. Add local h, p, and hp policies, conservative design/optimizer-state transfer, and convergence/DOF studies at fixed physical filter scales. |
| The original 16×16×32 cantilever input remains a two-iteration smoke case; separate centered-load and regional-role runs now each provide 15-update references, with the regional run matching CPU Serial and CUDA design histories. Paired assembled/matrix-free 64×32×32 CPU cases each have a 20-iteration baseline. This still leaves large 2D runs, high-cost option combinations, late continuation, and broader solver/physics/dimension interactions unmeasured. | Stage 2 sets common cell counts and resource budgets, tests each option in both states or across its enumerated values, and carries forward a reproducible coverage matrix. |
| Stored filter neighborhoods grow as a physical radius spans more cells. The 3D filter stages neighbor arrays on the host and uses 32-bit offsets. Refinement can exhaust memory or overflow offsets even with a matrix-free PDE. | Measure neighbor counts and setup peak separately, check sizes before allocation, and replace materialized neighborhoods on scale paths where they dominate. Validate filter values and transpose actions at matched physical radii. |
| Large 2D legacy matrix-free elasticity with CG-Jacobi failed at 1,500 iterations (residual 0.00814235) on 512×256; assembled CG-SSOR completed 20 outer iterations but needed a 3,000-iteration linear cap. The native deal.II MatrixFree CPU path now has 8×4 parity for CG-Jacobi and CGMG and a 512×256 CGMG run, while the earlier matrix-free CG-Jacobi probe remains nonconverged. The CGMG optimization also stops at the 0.1 move limit. Host quadrature, data transfers, robust projection work, and output can also dominate wall time. | Continue convergence studies past the fixed move limit and collect solver iteration, true-residual, setup/apply, and memory data. Compare additional preconditioners and compatible option combinations while keeping the assembled SSOR baseline and small parity cases as references. |
| Generated-domain geometry is only partially flexible: translated, variable-size 2D rectangles are verified for cantilever elasticity and `volume_to_sink` heat; half-MBB, `uniform_square_center_sink`, and all 3D cases still use canonical geometry. General imported or implicit geometries and broader boundary semantics remain unsupported. | Extend geometry support by explicit physics/problem slices, checking physical region mapping, filter and volume scaling, output coordinates, realization, and solid-only reanalysis for each. Preserve clear preflight limits for unqualified combinations. |
| Sparse SAND factorization, cut-cell conditioning, and CAD conversion each have distinct failure modes. Making them prerequisites would delay the first solid and the main CPU scale work. | Give each a bounded validation path and a measured support envelope. Reuse sharp reanalysis for later geometry work and record numerical, resource, and conversion failures explicitly. |

Task 2.C.3 additionally has a matched 40³ heat mapping comparison: two-field density and one-field sensitivity differ only in mapping, complete 20 updates at volume 0.4, and stay below 197,000 KiB peak RSS under sequential 4 GiB caps. Final compliances are 2.99554 and 2.97229, while gray fractions are 0.9478 and 0.9750; both remain move-bound. This comparison does not qualify convergence or realized topology. See [the filter-mapping report](benchmarks/filter-mapping-heat-3d.md). The matched 512×256 GCMMA/MMA screen now covers CSR, on-the-fly, and matrix-free operators at 20 updates. CSR/on-the-fly optimizer histories match byte for byte; matrix-free/on-the-fly objective histories differ by at most 1.57e−9, with matching solve counts. The matrix-free cases reduce peak RSS by 8.4–9.7% versus assembled/on-the-fly and cost 6.83×/14.83× wall time on these single runs. Both remain at the move limit, so convergence and performance qualification remain open; preconditioner and solver-iteration comparisons are next. See the [20-update storage comparison](benchmarks/gcmma-mma-heat-filter-storage-20-update.md) and [matrix-free comparison](benchmarks/gcmma-mma-heat-matrix-free-20-update.md). Task 2.C.4 (repeat default and high-cost convergence runs) is complete. The routine 80×40 MMA/RAMP run reached the 0.01 change tolerance at update 92 and its normal-output repeat matched exactly; the selected 64×32×32 high-cost run and its repeat both reached the 60-update cap at change 0.1 with byte-identical histories and matching solve diagnostics. The capped outcome is retained as evidence rather than counted as convergence. A 35-update 512×256 BESO screen reached binary volume 0.399994 and preserved all clamp/load cells, but its plain-averaged sensitivity design had 370 four-connected components. A 100-update extension with that same filter worsened compliance to 10.918161 and increased the component count to 471. Replacing the BESO plain averaging call with the existing density-weighted sensitivity filter produced a matched 35-update design with compliance 2.767762 and 313 components. A matched 80-update continuation is worse: compliance 2.803939, 320 components, and 315 tiny components containing 497 cells. Doubling the corrected filter radius reduces total components to 200 but raises compliance 6.8%. The checked large classic runs pass residual, volume, and attachment gates, but none produces a qualified topology. A separately selectable `BESO_CONNECTED` update now preserves four-neighbor connectivity while respecting attachments, exact discrete volume, and the 2% move budget. In a matched 64×32, 80-update run it reached volume 0.399902 with one component and compliance 2.98375; classic BESO reached the same volume with five components and compliance 3.02002. Serial and CUDA optimizer tests pass. The matched 512×256 connected screen reaches the same binary volume as classic BESO and reduces the component count from 313 to one, with no tiny islands; compliance is 0.16% higher and the residual, clamp, and load checks pass. The fixed-budget connectivity gate passes, while convergence and qualification on other problems and dimensions remain open. See [the connected large-grid report](benchmarks/beso-connected-512x256.md). See [the BESO diagnostic](benchmarks/beso-large-screen-512x256.md). Matched 20-update SIMP/RAMP continuation screens now cover 2D and 3D elasticity and heat; all remain at their move-limited caps, and the different material laws are not ranked by raw objective. See [the SIMP/RAMP report](benchmarks/simp-ramp-continuation-20.md). Task 2.C.3 remains in progress for broader large-case option coverage. Tasks 2.D.1 and 2.D.2 are complete for the checked 2D elasticity MMA/RAMP path: versioned checkpoints preserve the design, MMA state, history, and continuation position; CPU and CUDA design-kernel runs interrupted at update 5 resume to the same 20-update result within roundoff, incompatible geometry is rejected before solving, and the scale manifest records checkpoint mode. See [the restart report](benchmarks/restart-checkpoint-mma-ramp-2d.md). Continue broader C3 coverage. Task 2.D.3 now has fixed-density Q1/Q2 response ladders for half-MBB elasticity and the 2D square heat adaptation. The seven elasticity solves cover Q1 30×10–240×80 and Q2 30×10–120×40; six heat solves cover Q1 40²–160² and Q2 20²–80². Each ladder has three equal-analysis-DoF pairs, direct solver traces, recomputed residuals, time, and RSS. The heat ladder’s finest successive responses still change 1.40% (Q1) and 0.89% (Q2); its coarse Q2 point is strongly pre-asymptotic. Uniform fixed-density fields isolate PDE discretization and are not optimized-topology evidence. An optimized same-grid Q1/Q2 MBB pair now reaches the 0.01 change stop and saves density fields; Q2 compliance is 3.57% higher. A separate SciPy Q2 plane-stress assembly for the frozen Q2 field agrees with the application response within 2.62e-10 relative, with a 3.64e-12 free residual and 1.04e-11 force imbalance. A standalone NumPy/SciPy Q2 SIMP/OC trajectory reaches the 0.01 change stop in 165 updates at compliance 225.9780 versus 226.6103 from the application (0.279% difference), physical volume 0.5, and 114,072 KiB peak RSS; field comparison records mean absolute density difference 0.02024 and 2.33% threshold disagreement, so response agreement does not establish identical topology or a published reference. Continue broader Q2 mesh and independent literature reference work. See [the independent Q2 reference](benchmarks/mbb-q2-independent-reference.md). A Q1-designed thresholded solid now has matching Q1/Q2 plane-stress responses on the same 606 retained cells at 60×20, 120×40, and 240×80; Q1 extends further to 480×160 and 960×320. Successive Q1 response changes shrink to 2.42%, 1.67%, and 1.34%; Q2 changes by 1.41% from 120×40 to 240×80. These are fixed-density samples, not convergence certificates. Continue with Q2 mesh evidence, 3D levels, and an independent published Q2 reference. A first 3D Q1/Q2 fixed-density ladder now covers elasticity and heat at two equal-DoF rungs each, with an eight-run assembled-direct versus matrix-free CG-Jacobi comparison. Responses agree within 1.59e-12 relative; iterative residuals are below 1e-10. At the largest elasticity pair, iterative peak RSS is 64–69 MiB versus 371–395 MiB direct, with a runtime cost on these modest meshes. See [the 3D solver-path report](benchmarks/3d-q1-q2-solver-path.md) and [the fixed-density ladder report](benchmarks/3d-q1-q2-fixed-density.md). The earlier cell-center load approximation has been replaced by exact clipped-face traction integration: the 0.25×0.25 patch now has the same −0.0625 resultant on every rung, so the load footprint is consistent across the ladder. The 3D optimized-field Q2 response check now covers one conservatively coarsened 8×8×16 field; larger Q2 fields and refinement studies remain open. The next 2.D.3 work is deeper realized-solid Q1/Q2 evidence, further 3D h/p rungs, and an independent published Q2 reference. See the [optimized-field Q2 report](benchmarks/3d-cantilever-q2-optimized-reference.md), [fixed-density MBB h/p ladder](benchmarks/mbb-hp-convergence.md), [optimized MBB Q1/Q2 comparison](benchmarks/mbb-optimized-q1-q2-60x20.md), and [heat h/p ladder](benchmarks/heat-hp-convergence.md).

## Repository audit and fixes

The review reproduced the CPU and CUDA MVP runs, 3D heat realization, small operator parity checks, and half-MBB comparison. The independent Python top88 reference also passed. The large-run review used archived histories, solver traces, and available density fields.

- **Stage 1 realization and reruns.** The CPU and CUDA archives both reached the design-change tolerance after 123 iterations, with volume fraction 0.4. The runner covers optimization, extraction, and solid reanalysis in one invocation. A new `topd2.py realize CASE --density-field FIELD.vtu` command replays configured 2D or 3D extraction from a saved density field without rerunning optimization, and tests cover both artifact formats and source-run provenance. CTest now runs the case-runner, profile, geometry, record, attachment, and realization-acceptance suites; the gallery renderer's optional PyVista dependency is not needed by these tests.
- **Stage 2 stopping and material settings.** Case validation accepts `optimization.change_tolerance` for both physics and dimensions, and the application now passes it through all four model paths. Nondefault material floors are forwarded from the case runner into model APIs and checked in Serial/CUDA model tests. Model tests cover early exit and iteration limits on CPU Serial and CUDA; zero-traction cantilever cases verify 2D and 3D application summaries on CPU. End-to-end heat stopping cases and continuation completion still need checks. Case-controlled `minimum_density` now bounds design updates in both elasticity dimensions and both heat dimensions; `minimum_stiffness_ratio` now controls the ersatz elasticity stiffness in 2D and 3D. Heat rejects nondefault `minimum_stiffness_ratio` values instead of silently ignoring them and has a separate `minimum_conductivity_ratio` for its material floor. An 8×4 heat case with ratio 0.025 completed eight iterations on CPU and CUDA; objective histories matched within 3.2×10⁻¹⁵ and volume histories within 1.2×10⁻¹⁶. CPU/CUDA directional finite-difference tests cover 2D thermal compliance and mean temperature plus 3D mean temperature and volume-to-sink compliance using SIMP and RAMP at ratios 0.025, 0.2, and 0.8, with relative errors below 3×10⁻⁵ in 2D and 4×10⁻⁵ in 3D. RAMP checks cover both `q=0` (linear interpolation limit) and `q=2.4`; invalid ratios are rejected. End-to-end 2D and 3D RAMP cases at `q=0` and ratio 0.8 match across CPU/CUDA within 2.3×10⁻¹⁶ in objective history and 1.2×10⁻¹⁶ in volume history. Next compare optimization and realized designs across floor values and interpolation choices. OC preserves a feasible design when its descent gradient is identically zero; Serial and CUDA unit checks cover the update. Each run writes a machine-readable optimization summary with final objective, volume, iteration count, and stop reason; the scale runner cross-checks it against the optimization history and stores the stop reason in the manifest. The [zero-traction cantilever cases](cases/zero-load-cantilever-2d.json) and `cases/zero-load-cantilever-3d.json` stop after one unchanged OC update and report zero compliance.
- **Stage 2 solver selection and diagnostics.** `CG` is a distinct unpreconditioned method using identity preconditioning, separate from `CGJacobi`. The `minimal-cg` integration case now selects `CG`; CPU and CUDA CTest runs verify the resolved solver, residuals, and zero preconditioner setup. Matrix-free heat validation correctly advertises both `CG` and `CGJacobi`. `topd2 run` also rechecks backend compatibility after CLI overrides, so `--backend cuda` cannot bypass the Serial-only `matrix_free_cpu` restriction; a runner regression verifies rejection before application launch. Keep the existing residual and iteration traces. A new two-iteration 512×256 assembled CG-SSOR probe records three state solves (967–1,063 iterations), 0.00388 s cumulative setup, and 19.287 s cumulative preconditioner application at 375,541,760 B peak RSS; its 63.95 s runtime is instrumentation evidence only, not a performance comparison against the 20-iteration multi-threaded baseline. Compare preconditioners under matched thread and convergence settings, and define how traces handle zero-iteration solves and attribute setup costs when state and adjoint reuse a preconditioner.
- **Matched large 2D probes.** Tasks 2.A.1–2.A.6 are complete. The archive inventory is in `benchmarks/scale-coverage-inventory.md`; the frozen one-thread pair is in `benchmarks/scale-512x256-pair-protocol.md`; two-update probe results are in `benchmarks/scale-512x256-probe-results.md`, clean-source 20-update results are in `benchmarks/scale-512x256-20-update-results.md`, and the 100-update MatrixFree extension is in `benchmarks/scale-512x256-matrixfree-convergence.md`. The two-update probes use about 560 MiB peak RSS and have maximum true residuals below 1e-8. The clean-source 20-update assembled CGSSOR and native MatrixFree CGMG runs used 358.28/357.99 MiB and had maximum residuals 9.993e-9/9.979e-9. Their history objectives differ by at most 8.48e-9; cell-average density differs by at most 1.193e-7. Both meet the 60-minute and 48-GiB large-tier limits but stop at the fixed 20-update budget with maximum design change 0.1. These are scale comparisons, not convergence or general speedup claims. The large 2D heat pair in `benchmarks/scale-512x256-heat-results.md` passes fixed-design parity and the same scale gate, with artifacts under `docs/assets/data/heat-512x256-largecpu/`. Tasks 2.B.1–2.B.3 are complete; matched small direct-reference and 512×256 assembled CG/Jacobi/SSOR probe results are archived in `benchmarks/preconditioner-comparison-2d.md`. Plain CG reaches the fixed 3,000-iteration cap at scale (reported estimate 2.9112e-5, no recomputed residual because the solve throws); Jacobi and SSOR complete two updates below 1e-8 true residual. These are one-thread fixed-budget probes, not convergence or speed-ranking claims. Task 2.B.4 is complete: exact CSR neighbor counts are forecast before allocation; the 2D builder visits only its bounded local stencil; the 512×256 stored count and 40³ row-by-row count match the forecasts. The low-storage on-the-fly filter matches CSR forward, transpose, and sensitivity actions within 1e-13 in CPU/CUDA 2D/3D tests. Fixed-radius 2048×1024 and 80³ estimates exceed the 32-bit CSR entry limit and remain preflight-only. See [filter growth results](benchmarks/filter-growth-estimates.md). Task 2.C.2 later wired case/model selection and complete paired optimization runs for on-the-fly storage across all four physics/dimension combinations. Task 2.B.5 is complete: matched output-cadence runs confirm identical optimization histories while optimization-only omits final density, realization, and reanalysis files; output phase timing dropped in this small diagnostic, while RSS is treated as noisy. Nonprojected equal density fields now alias shared Kokkos storage, and inactive 3D heat constraint buffers are not allocated. A separate realization run consumed the archived 16×16×32 density and produced a validated STL. See [optimization-only/output cadence results](benchmarks/optimization-output-cadence.md). Task 2.C.1 is complete: the per-physics/dimension option matrix records accepted combinations, model/case wiring, coverage IDs, and preflight restrictions; all 24 archived inputs revalidated. Task 2.C.2 is complete: case-level CSR/on-the-fly filter storage now runs in all four physics/dimension pairs with CPU/CUDA parity. See [option compatibility](benchmarks/option-compatibility-matrix.md) and [filter-storage integration results](benchmarks/filter-storage-integration.md). Task 2.C.3 is in progress; see [C3 large option probes](benchmarks/scale-option-probes-c3.md). Normal-output mirrors now match optimization-only histories exactly and produce parseable VTUs. A matched volume-only OC/MMA screen at fixed SIMP p=3 and projection beta=8 covers all four grids; neither optimizer dominates across them. A bounded solver-path screen now covers alternate settings in all four grids. Completed objective histories match within 9.31e-8; two near-cap first attempts completed after raising their iteration budgets. Wall times are not ranked because thread settings differ. See [solver-path screen](benchmarks/solver-path-screen-c3.md). A fixed RAMP q=2.4 screen covers all four grids and is grayer than SIMP p=3 in each four-update case. A 20-update RAMP continuation (q=0 to 2.4 over 12 updates) lowered gray fraction in all four grids but stopped at each iteration cap. Extending 64×32×32 elasticity to 60 updates with a 0.01 change tolerance still ended at its cap with change 0.1 and gray fraction 0.1740; a normal-output repeat had byte-identical optimization history and matching solve identities/residuals. The 60-update STL is watertight and manifold, with volume-consistent whole voxels; solid reanalysis (80,856 DoFs) reports compliance 0.10827, maximum displacement 3.11739, free residual 5.07e-11, and force imbalance 1.34e-11. These are fixed-budget screening and realization checks, not convergence or topology-quality rankings. See [fixed RAMP screen](benchmarks/material-law-screen-c3.md), [20-update continuation](benchmarks/material-law-continuation-20.md), and [60-update repeat and realization](benchmarks/material-law-continuation-60.md). The 20-update MMA move-limit sensitivity probe reached its configured cap at both 0.1 and 0.05; this confirms bound sensitivity but not convergence. A matched 20-update CGSSOR continuation reproduces the CGJacobi objective, volume, grayness, and design-change histories to roundoff, while reducing mean solver iterations 36% at 13% higher wall time and similar RSS. Both stop at the iteration limit and remain move-bound. Matched 20-update OC/MMA RAMP screens now cover 512×256 2D and 64×32×32 3D elasticity. Both stopped at their fixed budgets with maximum design change 0.1. MMA had a 2.50% lower final compliance and slightly more grayness than OC in 2D; in 3D MMA had 0.76% lower compliance and slightly less grayness. The metric ordering differs by dimension for grayness; no optimizer dominates all reported measures. Matched 20-update OC/MMA RAMP comparisons now cover elasticity and heat in both 2D and 3D. All four pairs maintain volume and residual limits but remain move-bound; the OC heat realizations pass whole-voxel STL and independent heat-balance checks. The 3D heat comparison reports OC compliance 3.296384 versus MMA 4.162085 at 20 updates, but this fixed-budget result does not rank convergence or topology quality. Next return to high-cost convergence and repeat coverage. The routine 80×40 MMA/RAMP cantilever met the 0.01 maximum-change tolerance at update 92; a normal-output repeat had a byte-identical history and produced a validated STL with independent solid reanalysis. This verifies stopping and realization on the routine grid. Repeat a high-cost case with the same criterion; the 64×32×32 elasticity run remains move-bound at its 60-update cap. See [routine convergence and realization](benchmarks/routine-ramp-convergence-80x40.md). See [2D OC/MMA comparison](benchmarks/ramp-continuation-optimizer-2d.md), [3D OC/MMA comparison](benchmarks/ramp-continuation-optimizer-comparison.md), [move-limit sensitivity](benchmarks/move-limit-sensitivity-c3.md), and [CGSSOR comparison](benchmarks/ramp-continuation-cgssor-comparison.md), and [3D heat OC/MMA comparison](benchmarks/ramp-continuation-optimizer-heat-3d.md).
- **Stages 2 and 3 output choices.** The runner now supports both saved VTU and in-memory realization. Expose and test the planned saved-field and in-memory paths, including optimization with no density export. Robust projection exports the intermediate field, and its volume constraint uses the dilated field. Expose explicit eroded, intermediate, and dilated output selections and identify the field behind each volume, grayness, and realization metric. The archived 40³ heat runs agree in objective history, and only the assembled run has a saved density field. Archive both fields for the next comparison and gate parity by physical cell location with a tolerance appropriate to the export precision.
- **Large 2D heat scale coverage.** Task 2.A.6 is complete. The unit-square 512×256 uniform-source/centered-sink heat pair passes initial fixed-design parity (relative objective delta 1.13e-10) and two-update residual/volume checks before the matched 20-update runs. Both operators use 464.6 MiB and have maximum recomputed residual below 5.12e-9; density fields agree within 5.96e-8. Both runs stop at the 20-update cap with maximum design change 0.1. The generic FEValues matrix-free path is substantially slower in this single run, so investigate separately. See `benchmarks/scale-512x256-heat-pair-protocol.md`, `benchmarks/scale-512x256-heat-results.md`, and `docs/assets/data/heat-512x256-largecpu/`.
- **Fixed-density reference solves.** Task 2.B.1 is complete. The explicit `run_mode: fixed_density_reference` evaluates the initial uniform density with zero optimizer updates. Small heat and elasticity cases compare assembled SparseDirectUMFPACK against assembled and generic matrix-free CGJacobi and against the optimization initial response. CPU Serial and CUDA-enabled CTest suites pass; maximum relative response difference is below 3e-14, with identical density outputs. See `benchmarks/fixed-density-reference-2d.md`.
- **Optimization phase timings.** Task 2.B.2 is complete. Timing schema v2 reports model initialization, cumulative projected-volume correction, full design-evaluation, and optimizer-update durations. The nested scopes and boundaries are recorded in each timing file and validated in the scale manifest; schema v1 remains readable with the new fields marked unavailable. Four small 2D heat/elasticity CPU/CUDA cases verify the measurements. They are instrumentation checks, not convergence or performance comparisons. See `benchmarks/optimization-phase-timings-2d.md` and `docs/assets/data/optimization-phase-timing-2d/`. See `benchmarks/preconditioner-comparison-2d.md` for the completed matched preconditioner comparison (task 2.B.3). Task 2.B.4 is complete; see `benchmarks/filter-growth-estimates.md`. Next: task 2.B.5, checking disabled work and allocations.
- **Stage 4 case validation.** The capability registry and runner now accept the narrow Serial 2D Q1 SAND_SQP heat and plane-strain elasticity cases while rejecting unsupported SAND dimensions, meshes, operators, solvers, and options before solving. The runner also rejects backend overrides that conflict with the selected operator before creating outputs or invoking the application. Keep accepted input options tied to the actual driver, and reject incompatible settings or fields the selected path would silently ignore. KS maximum von Mises stress is an MMA inequality for the declared 2D assembled Q1 cantilever contract. SAND fixed-state and fixed-density KS response partials pass directional checks on two meshes. The assembled NAND adjoint total density gradient now passes independent directional checks on Q1/SIMP and Q2/RAMP; broader meshes and optimizer-level response coverage remain open. See `benchmarks/elasticity-ks-stress-gradient.md`. Continue verifying that requested responses and gradients reach the optimizer and that resolved cases and results identify the response actually used.
- **Stage 4 sampled heat input.** Generated-rectangle 2D heat and generated-box 3D heat cases accept case-relative sampled-source CSVs with up to 4,096 finite nonnegative values, both at the top level and independently per heat load case. The 2D grid uses bilinear interpolation; 3D stacks y-by-x rows into z slabs separated by blank lines and uses trilinear interpolation. The runner archives each source and solves from its copy. A 2×2×2 single-source update matches on CPU and CUDA to 1.1e−14; a no-sample control confirms the field changes the response. Two-load 4×4 2D and 2×2×2 3D CPU/CUDA cases report distinct per-case responses, exact density parity, and objective-history differences below 4.5e−16 under 4 GiB caps; the new 3D run differs by at most 1.1e−14 in objective and 1.1e−14 in per-load responses. CPU/CUDA backend tests cover interpolation and out-of-domain behavior. These are wiring smokes, not converged designs. Sampled fields on imported meshes, nonuniform coordinates, elasticity loads/materials, and profile schemas beyond heat remain open. See [the 3D sampled-source report](benchmarks/sampled-heat-source-3d.md) and [the multi-load report](benchmarks/sampled-heat-load-cases.md).
- **Stage 8 documentation and evidence.** README capability descriptions now include host matrix-free elasticity paths and the native 2D CGMG status. Use consistent run IDs across the roadmap, gallery, and manifests. Some large-run manifests record a commit and a dirty worktree flag without identifying the modified source. Archive the exact source and dependency state, relative artifact paths, hashes, and build and run provenance with each published result. Retain the archived 20-iteration scale runs as fixed-budget evidence, and require separate convergence and resource results for the remaining Stage 2 combinations.

## Work order and parallel work

The [ordered task checklist](https://joconn819.github.io/TO_D2/plan.html#work-order) breaks all eight stage gates into work groups and individually linkable tasks. Each task names the change or run and what to check before moving on. Use the detailed stage requirements below for numerical thresholds and technical contracts. The [Stage 2 archive inventory](benchmarks/scale-coverage-inventory.md), [matched 512×256 probe pair](benchmarks/scale-512x256-pair-protocol.md), [two-update probe results](benchmarks/scale-512x256-probe-results.md), the [clean-source 20-update results](benchmarks/scale-512x256-20-update-results.md), the [100-update MatrixFree convergence outcome](benchmarks/scale-512x256-matrixfree-convergence.md), and the [large 2D heat protocol](benchmarks/scale-512x256-heat-pair-protocol.md) and [results](benchmarks/scale-512x256-heat-results.md) complete tasks 2.A.1–2.A.6. Tasks 2.D.1–2.D.2 complete the first checkpoint/restart slice; see the [MMA/RAMP resume report](benchmarks/restart-checkpoint-mma-ramp-2d.md). The [fixed-density reference report](benchmarks/fixed-density-reference-2d.md) completes task 2.B.1. Tasks 2.B.1–2.B.4 are complete. Task 2.B.5 is complete; see [optimization-only/output cadence results](benchmarks/optimization-output-cadence.md). Task 2.C.1 is complete; see [option compatibility matrix](benchmarks/option-compatibility-matrix.md). Tasks 2.C.1 and 2.C.2 are complete; see the [option compatibility matrix](benchmarks/option-compatibility-matrix.md) and [filter-storage integration report](benchmarks/filter-storage-integration.md). Task 2.C.3 is underway: large-grid robust-projection, SIMP, phase-field, and MMA probes compare CSR/on-the-fly storage in all four physics/dimension pairs; histories match exactly and on-the-fly reduces peak RSS by 41–89% at a runtime cost. Normal-output mirrors match optimization-only histories exactly and produce parseable VTUs. A matched volume-only OC/MMA screen at fixed SIMP p=3 and projection beta=8 now covers all four grids; neither optimizer dominates across them. These four-update runs are not convergence evidence. See [C3 large option probes](benchmarks/scale-option-probes-c3.md); the 60-update RAMP elasticity case and its normal-output repeat both stop at the 0.1 move limit (0.01 requested); matched histories and solver identities/residuals pass, with resource and STL checks archived. See [60-update continuation and realization](benchmarks/material-law-continuation-60.md). A separate Q1 heat reference matches one initial and one optimized fixed-density response, but arbitrary-field application direct solves and academic reference coverage remain open. See [heat reference protocol](benchmarks/heat-uniform-square-center-sink-reference-protocol.md) and [results](benchmarks/heat-uniform-square-center-sink-reference-results.md). The move-limit probes and matched 60-update repeat now document the high-cost cap outcome; task 2.C.4 is complete. Continue task 2.C.3 with remaining large-case option coverage; tasks 2.D.1–2.D.2 now complete the initial MMA/RAMP checkpoint slice. Task 2.D.3 now has fixed-density Q1/Q2 response ladders for half-MBB elasticity and the 2D square heat adaptation. The seven elasticity solves cover Q1 30×10–240×80 and Q2 30×10–120×40; six heat solves cover Q1 40²–160² and Q2 20²–80². Each ladder has three equal-analysis-DoF pairs, direct solver traces, recomputed residuals, time, and RSS. The heat ladder’s finest successive responses still change 1.40% (Q1) and 0.89% (Q2); its coarse Q2 point is strongly pre-asymptotic. Uniform fixed-density fields isolate PDE discretization and are not optimized-topology evidence. An optimized same-grid Q1/Q2 MBB pair now reaches the 0.01 change stop and saves density fields; Q2 compliance is 3.57% higher. A separate SciPy Q2 plane-stress assembly for the frozen Q2 field agrees with the application response within 2.62e-10 relative, with a 3.64e-12 free residual and 1.04e-11 force imbalance. A standalone NumPy/SciPy Q2 SIMP/OC trajectory reaches the 0.01 change stop in 165 updates at compliance 225.9780 versus 226.6103 from the application (0.279% difference), physical volume 0.5, and 114,072 KiB peak RSS; field comparison records mean absolute density difference 0.02024 and 2.33% threshold disagreement, so response agreement does not establish identical topology or a published reference. Continue broader Q2 mesh and independent literature reference work. See [the independent Q2 reference](benchmarks/mbb-q2-independent-reference.md). A Q1-designed thresholded solid now has matching Q1/Q2 plane-stress responses on the same 606 retained cells at 60×20, 120×40, and 240×80; Q1 extends further to 480×160 and 960×320. Successive Q1 response changes shrink to 2.42%, 1.67%, and 1.34%; Q2 changes by 1.41% from 120×40 to 240×80. These are fixed-density samples, not convergence certificates. Continue with Q2 mesh evidence, 3D levels, and an independent published Q2 reference. A first 3D Q1/Q2 fixed-density ladder now covers elasticity and heat at two equal-DoF rungs each, with an eight-run assembled-direct versus matrix-free CG-Jacobi comparison. Responses agree within 1.59e-12 relative; iterative residuals are below 1e-10. At the largest elasticity pair, iterative peak RSS is 64–69 MiB versus 371–395 MiB direct, with a runtime cost on these modest meshes. See [the 3D solver-path report](benchmarks/3d-q1-q2-solver-path.md) and [the fixed-density ladder report](benchmarks/3d-q1-q2-fixed-density.md). The earlier cell-center load approximation has been replaced by exact clipped-face traction integration: the 0.25×0.25 patch now has the same −0.0625 resultant on every rung, so the load footprint is consistent across the ladder. The 3D optimized-field Q2 response check now covers one conservatively coarsened 8×8×16 field; larger Q2 fields and refinement studies remain open. The next 2.D.3 work is deeper realized-solid Q1/Q2 evidence, further 3D h/p rungs, and an independent published Q2 reference. See the [optimized-field Q2 report](benchmarks/3d-cantilever-q2-optimized-reference.md), [fixed-density MBB h/p ladder](benchmarks/mbb-hp-convergence.md), [optimized MBB Q1/Q2 comparison](benchmarks/mbb-optimized-q1-q2-60x20.md), and [heat h/p ladder](benchmarks/heat-hp-convergence.md).

Read the stages in the order below. Finish each acceptance gate before starting the next stage on the main path. With multiple contributors, start the independent work listed in the last column once its stated input is available. Integrate and verify it at the numbered gate.

| Order | Required work and dependency | Work that can proceed in parallel |
| --- | --- | --- |
| 1 | Deliver a 2D density-to-solid MVP using the existing cantilever path. First freeze the field and boundary contract, then extract, validate/export, reanalyze, and run the end-to-end case. | Once the contract is fixed, build geometry fixtures and the solid-only solver adapter independently. Draft scale manifests and instrumentation without changing the MVP gate. |
| 2 | Establish large conformal CPU NAND runs and option coverage. Start from the verified MVP artifacts and conventions. Measure first, then fix the dominant bottlenecks and rerun the matrix. | Solver/preconditioner, filter/design storage, and output profiling can proceed independently after the common benchmark and timing schema are fixed. |
| 3 | Extend realization to native 3D and heat, and verify geometric and reanalysis accuracy at representative sizes. Reuse Stages 1 and 2. | 3D extraction and heat reanalysis can start independently once the MVP artifact and boundary-tag contract is stable. Scale qualification uses Stage 2. |
| 4 | Make conformal problems easier to define, then add reusable case components, independent boundary conditions and response limits per load case, flexible objectives, and optimizer support for multiple inequalities. Preserve the scaled path and generalize the interfaces proved in Stages 1–3. | Mesh/tag import, load-case state handling, and response/constraint integration can proceed independently once the case and derivative contracts are fixed. Benchmark definitions can be prepared from Stage 1 onward. |
| 5 | Validate GPU-resident conformal NAND after the CPU operator and solver interfaces are stable. | Stage 6 derivative work can start once the shared residual interface from Stage 4 is stable. Stage 7 fixed-domain heat work can start once the conformal import and reanalysis contracts are stable. |
| 6 | Integrate and validate SAND using the shared residual and the established scale protocol. | Conformal SAND and fixed-domain implicit heat use separate solver experiments. Integrate them at their own numbered gates. |
| 7 | Verify fixed implicit geometry, then add an evolving sharp interface. Use Stage 3 realization and Stage 4 case/tag contracts. | After the cut heat tests pass, extend cut elasticity and develop shape-update fixtures independently. |
| 8 | Finish the 16-case suite, run the frozen experiments, and package the reproducible release. Use the capability and scale evidence from all prior gates. | Assemble benchmark references and report tooling as the validated raw runs become available. |

### 1. Deliver the 2D density-to-solid MVP

1. **Freeze one case and its inputs.** Start with an 80×40 generated cantilever and the existing Serial NAND, OC, two-field density-filter, fixed SIMP, and compliance/volume path. Use a small assembled direct solve for the reference and the existing case runner for optimization. Start from uniform density 0.40 with a volume target of 0.40. Use a 0.01 maximum design-change tolerance and a 150-iteration cap as initial settings. Freeze the final settings, load, filter radius, and solver tolerance after the reference run. Define the realization input as the named final cell-density field and its mesh, resolved settings, length unit, and support/load tags. For future robust output the intermediate field is the nominal realization input. Take the source from the solver artifact even if a gallery image is also available.
2. **Extract and export one physical part.** Make realization an optional rerunnable postprocess. On the regular grid, keep cells with density at or above a recorded threshold, starting at 0.5. Trace the kept cells' exterior and hole loops and extrude their triangulated boundaries and caps by a stated thickness, initially 0.05 times the domain height. Preserve the original clamp and loaded boundary segments using explicit one-cell attachment strips for this fixture. Use edge connectivity and report the area added by the strips. Export a closed planar profile, a watertight STL, and a machine-readable realization record with units, thickness, threshold, area, enclosed volume, boundary tags, and source run ID.
3. **Validate geometry before accepting it.** Check closed, consistently oriented, nonintersecting boundaries and a single edge-connected load-bearing component. Verify clamp and load tags, watertight manifold edges, and positive enclosed volume. Check that the STL volume agrees with the kept area times thickness within 0.1%. Test a rectangle, a profile with a hole, and a point-contact or disconnected fixture that must fail. Record failed thresholds and connectivity. If 0.5 misses the area or connectivity gate, sweep documented thresholds around it. Freeze a passing threshold in the example case and retain the metrics for the sweep.
4. **Reanalyze the same part.** Use the retained cells as a conforming, solid-only mesh with full material properties and the existing 2D cantilever plane-strain law. Preserve tagged supports and applied traction, and check applied and reaction resultants. Report density-model compliance, solid-only compliance and displacement, the relative compliance change, realized area fraction, and any area added at attachments. Use the planar solve's per-unit-thickness convention for both compliance values and document the extrusion thickness in the geometry record. Plane-stress cantilever support remains a planned extension; keep both plane stress and plane strain in the full release scope.
5. **Verify one command from a clean CPU build.** Check the existing cantilever state and directional-derivative tests, then make `python3 tools/topd2.py run cases/mvp-cantilever-solid.json --executable build/app/topd2 --output-dir build/mvp` produce the resolved case, density VTU, history, geometry artifacts, validation, and reanalysis record. Add the case and realization invocation at this stage. The saved-field `topd2 realize` CLI reruns extraction, and the MVP acceptance check requires the regenerated profile, STL, and realization record to match the integrated run byte for byte.

**Exit gate.** The fixed case lowers compliance from the feasible uniform design and satisfies the density volume bound within 0.001 in volume fraction. The STL is watertight and clamp-to-load connected. Realized area fraction is within 0.02 of the case target, including attachment area. The solid solve has relative free-DOF residual at most 1e-8 and relative force-balance error at most 1e-6. Report any compliance loss as a separate metric. The deliverable is an inspectable physical part with quantified performance. CAD conversion, smoothed interfaces, and native 3D optimization are later gates.

**Status: end-to-end acceptance passed.** The CPU and CUDA runs passed the solid-only reanalysis and output checks. The final 80×40 case met the stopping, geometry, and solid-solve gates. The acceptance checker also replays realization from each backend's saved density VTU and requires byte-identical profile, STL, and realization-record artifacts.

### 2. Make large conformal NAND runs routine with selectable options

#### Scale targets and measurement protocol

| Tier | 2D target | 3D target | Use |
| --- | --- | --- | --- |
| Routine | Small checked-in cases | Small checked-in cases | Case validation, numerical parity, geometry fixtures, and switch combination checks |
| Reference | 80×40 or a matched literature mesh | 16×16×32 (8,192 cells) | Direct/iterative parity where feasible, derivative checks, and debugging |
| Large CPU gate | 512×256 (131,072 cells) | 64×32×32 (65,536 cells) for elasticity and 40³ (64,000 cells) for heat | Both physics, CPU execution, and compatible option coverage using assembled and matrix-free iterative paths |
| Stretch | 1024×512 (524,288 cells) | 128×64×64 (524,288 cells) for elasticity and 80³ (512,000 cells) for heat | Locate memory, convergence, and runtime limits for each measured path |

Historical 512×256 runs include a multi-threaded assembled CG-SSOR baseline (338.03 s wall; 588,300,288 B peak RSS) and a native `matrix_free_cpu` + CGMG run (2:08.82 wall; 574,536 KiB peak RSS; compliance 22.387255632983699→3.1976912744151336; volume 0.4). The matched clean-source one-thread task 2.A.4 pair is separately archived in `benchmarks/scale-512x256-20-update-results.md`. The matrix-free CG-Jacobi probe did not converge. The CGMG design reached the 0.1 move limit, so both runs are scale baselines rather than converged designs. The 2D cantilever path now writes a per-evaluation state-solver trace; its 512×256 CGMG run used 9–34 iterations (mean 23.86), with a maximum recomputed relative residual of 9.98e-9. For symmetric compliance, the state is reused as the adjoint. The residual is for the constrained algebraic system, distinct from the unconstrained free-equilibrium residual. The 2D heat path records state solves and separate mean-temperature adjoints. 3D heat now has traces for both 40³ operator paths, and both 64×32×32 assembled and matrix-free elasticity runs record 21 state solves. The trace-enabled matrix-free rerun took 2,294.32 s at 894,136,320 B peak RSS; iterations were 416–445 (mean 427.29), maximum recomputed residual was 9.99e-9, and history plus all density values match the prior archive exactly. See [`docs/assets/data/elasticity-cantilever-512x256-largecpu/`](docs/assets/data/elasticity-cantilever-512x256-largecpu/) for the assembled SSOR baseline and legacy CG-Jacobi failure, and [`docs/assets/data/512x256-mg/`](docs/assets/data/512x256-mg/) for the native MatrixFree CGMG run. Use the existing [16×16×32 cantilever](cases/elasticity-cantilever-16x16x32.json) as the 3D reference anchor. Its two outer iterations establish a smoke case; a separate centered-load run provides a 15-iteration reference. The first large CPU elasticity baseline is the 64×32×32 case: 20 completed outer iterations, 38:35.45 app wall time, and 893,366,272 B peak host RSS, using CPU Serial, one thread, OC, SIMP p=3, and matrix-free CG-Jacobi. Large-tier 40×40×40 heat-to-sink runs also completed 20 iterations with assembled and matrix-free CG-Jacobi. The assembled run used 19.87 s and 1,421,418,496 B peak RSS; the matrix-free run used 59.43 s and 1,421,516,800 B. Both stayed within the proposed resource budget. A matched matrix-free normal-output rerun used 154.05 s and 1,209,655,296 B peak RSS, wrote the final 64,000-cell density VTU, and skipped realization/reanalysis. Its 21-row history matches the optimization-only baseline within 1.05e-13 objective, 5.00e-15 volume, and 8.98e-14 maximum-change differences; all solver iteration counts match and residuals differ by at most 4.61e-15. See the [output-cadence report](benchmarks/heat-40cubed-output-cadence.md). The elasticity assembled and matrix-free comparisons also stayed below budget. These 20-iteration results are scale baselines, not converged designs; each reached the 0.1 move limit. The 64×32×32 elasticity case ran on an AMD Ryzen 7 7435HS workstation with 16 logical CPUs, in Release mode with the CUDA 13.3 nvcc wrapper/GCC 15.2, deal.II 9.9.0-pre, and Kokkos 5.3.1. CUDA kernels were not used by that CPU run. See its [run summary](docs/assets/data/elasticity-cantilever-64x32x32-largecpu/run.json) and [sanitized manifest](docs/assets/data/elasticity-cantilever-64x32x32-largecpu/scale-manifest.json). The proposed large CPU budget remains a 16-core, 64 GiB workstation or equivalent, at most 48 GiB peak host RSS, and at most 60 minutes per run of 20 completed outer iterations including setup and requested output. The completed large-tier CPU runs are below these limits, but they do not cover all required dimensions, solver paths, or design options.

1. **Capture a baseline.** The scale runner and JSON manifest schema are implemented for full optimization runs and 2D elasticity solid-profile reanalysis. The full-run manifest records mesh, filter radius and cell widths, outer-loop responses, available files, whole-app elapsed time, and peak host RSS. The 64×32×32 CPU elasticity and 40×40×40 CPU heat baselines now each cover assembled and matrix-free iterative paths. The elasticity solver pair also has closely matching iteration histories and density fields. The heat assembled repeat also exercised final density VTU output. App timing JSON separates pre-dispatch application initialization, the complete `optimize_*` call, the model outer loop, and CSV/VTU output writes. The model-loop clock fences Kokkos work before stopping. `optimization_call_seconds - optimization_loop_seconds` includes model setup, initial evaluation, and finalization; it is explicitly not a pure setup timer. Future scale runs collect these app timings into their manifests. Fixed-design support currently means solid-only 2D elasticity reanalysis; it does not provide a general fixed-density PDE solve or isolate solver time. The case and app CLIs now select final density export or no density file, and the scale runner's optimization-only mode skips both density export and realization. History remains written every iteration; per-iteration density output is unsupported. Compiler identity/version, deal.II and Kokkos package versions, build mode, and generator are captured from the executable's matching CMake build tree when available. The 2D elasticity cantilever and 2D heat paths now export per-evaluation state-solver iterations, recomputed constrained-system residuals, and preconditioner setup/apply times in separate CSVs without changing optimization-history schema; the 40³ heat matrix-free path now has both optimization-only and normal-output scale evidence, with output parity checked against the matched archive; the heat trace includes separate mean-temperature adjoint rows, and the scale runner validates and summarizes both current and archived traces. Optimization summaries now write the measured `DoFHandler::n_dofs()` as `optimization_dofs`; the scale manifest keeps that separate from `degrees_of_freedom` for solid-only reanalysis. CPU output checks verify Q1/Q2 counts for heat and elasticity in both dimensions. Filter summaries and scale manifests now record stored nonzero neighborhood column entries as `filter_neighbor_count`; a radius-zero identity mapping reports zero stored entries. This is a filter-storage growth proxy and excludes row offsets and construction-time host staging. Both large 3D elasticity paths already have archived traces. Remaining baseline work includes collecting preconditioner timings on the large comparison cases and adding projection volume-correction work, optimizer/gradient breakdown, transfer bytes/time, and device memory. Realization timing remains separate. Continue with distinct run IDs, preserve complete build/environment provenance, and exercise optimization-only and normal output protocols where the application supports them. Benchmark realization on a saved valid field when a short stress run has yet to produce a valid part.
2. **Remove growth bottlenecks in measured order.** Check predicted counts and index ranges before building filter data. Use a structured stencil or on-the-fly traversal if stored neighbors, host mirrors, or index ranges limit refinement. Compare filter outputs and adjoint transpose identities with the existing reference. Check the filter with both a radius proportional to cell width and a fixed physical radius across refinement. If the fixed physical radius is too expensive, measure a scalable alternative and verify any change in filtering behavior before adding it as a separately named choice. Measure any extra state solves triggered by projection updates and reuse results while the active coefficient and boundary data are unchanged. Reuse preconditioner setup where the operator and design permit. Make the iterative preconditioner a first-class case choice independent of the state solver and operator representation wherever compatible. Establish no-preconditioner, Jacobi, and assembled SSOR behavior first, the first selectable geometric-MG path is now implemented for generated 2D Q1 matrix-free heat and compared at 512×256; continue testing its refinement and response coverage, and consider algebraic multigrid for scalar systems outside that contract. For SAND, evaluate block or Schur-complement preconditioners for its coupled KKT systems. For each choice record setup/apply time, memory, iteration count, and true residual; check SPD/compatibility requirements and compare solutions against the direct reference. Add a stronger preconditioner where Jacobi misses the budget, compare operator and adjoint actions to assembled references, and verify the matrix-free path avoids allocating a global matrix. Reuse buffers and avoid building inactive fields or writing unrequested output.
3. **Exercise all supported switch values.** Maintain a case compatibility matrix with test IDs, resource envelope, and run status. Cover OC and MMA; identity/no-filter, one-field sensitivity, two-field density, and three-field projected mappings; SIMP and RAMP with fixed and continued parameters (including linear settings SIMP p=1 and RAMP q=0); projection off/single/robust with fixed and continued beta; regularization off/gradient/double-well/phase-field; assembled and matrix-free iterative operators; each supported preconditioner and its valid solver/operator combinations; and final field output and realization off/on where available. The four identity-mapping smoke cases now span heat and elasticity in both dimensions and pass on CPU Serial and CUDA design-kernel backends with output and history-parity checks; they validate wiring, not convergence or scale. Add the in-memory realization path alongside the existing saved-field path, and exercise realization with density output disabled. Model an off setting explicitly when it is absent today and verify disabled computations skip their setup, work, and allocations. Document each dependency, such as projection requiring the three-field mapping and direct solves requiring assembly. Keep sparse direct and plain CG available as declared reference paths with measured limits. Matrix-free off must have a large-scale assembled iterative path. GPU off must have the same CPU scale gate.
4. **Use coverage tiers so the matrix remains runnable.** Enumerate valid discrete combinations on routine cases and verify preflight failures for incompatible combinations. At the large tier, cover every valid setting for both physics in each dimension, compatible pairs of scientific options, and high-cost stacks such as robust projection with continued material law, phase-field regularization, MMA, and output. Compute coverage from the manifest. Run short scheduled probes of remaining compatible large-tier combinations in bounded batches, and promote a failing combination to the 20-iteration suite once fixed. Measure default and high-cost cases through convergence at the large tier with recorded stops, including cold and repeated runs for published timings. Start a large stress case near the final continuation values so the resource gate includes the hardest solves. Qualify later switches under this same policy before advertising large support.
5. **Gate accuracy and recovery.** For comparable solver/backend settings, verify relative free-DOF residual at most 1e-8, volume-bound violation at most 0.001, and fixed-design responses within a predeclared reference tolerance, initially 1e-4 relative. Compare optimizer and physics choices using their own objectives and constraint checks. For long runs, add versioned restart checkpoints with mesh identity, design mapping, optimizer state, and continuation step. Include checkpoint off/on in the scale manifest once restart is available. Verify a resumed run against an uninterrupted run and exercise any requested export at the end.

6. **Measure h/p discretization convergence.** At fixed geometry and physical filter length, compare h-refinement, p-refinement, and selected hp strategies for both physics and dimensions. Include uniform and local refinement where supported. Track DOFs, estimator or refinement criteria, solver work, response and constraint changes, and sensitivity of the optimized and realized designs. Keep analysis-mesh refinement distinct from design-grid refinement and verify conservative design-field transfer, volume enforcement, boundary tags, and restart behavior after each mesh change.

**Current Stage 2.D.3 increment.** A fixed-density rectangular cantilever rung now matches the 16×16×32 optimized reference scale: Q1 16×16×32 and Q2 8×8×16 each use 28,611 global DoFs and the same exact centered 0.20×0.20 traction patch (resultant −0.04). Assembled direct and matrix-free CG-Jacobi responses agree within 1.8e-12 for Q1 and 2.6e-14 for Q2. Sequential runs stayed below 1,057,000 KiB RSS under an 8 GiB cap. The measured 1,024-cell Q2 direct run peaked at 791,040 KiB, so the Python and compiled-CLI preflight cap is now 1,024 cells; larger direct-Q2 meshes remain unqualified. A third Q1 3D cube rung at 32³ now has matched equal-DoF Q2 16³ matrix-free CG-Jacobi responses for both elasticity and heat. The 35,937-DoF heat responses differ by 0.0244%; the 107,811-DoF elasticity responses differ by 0.5477%. A further Q2 32³ matrix-free rung now covers both physics: heat uses 274,625 DoFs, 91 iterations, a 5.42e−11 residual, 29.81 s, and 138,940 KiB; elasticity uses 823,875 DoFs, 1,136 iterations, a 5.23e−11 residual, 29:46.74, and 146,028 KiB. Both were sequentially process-capped at 4 GiB. A first elasticity solve at 1e−10 tolerance slightly missed the recomputed residual gate; the archived accepted repeat requests 5e−11. The matrix-free 3D Q2 preflight now permits 32,768 cells to admit this measured rung, while assembled iterative Q2 stays capped at 8,192 cells and direct Q2 at 1,024 cells. Larger Q2 meshes and optimized-design convergence remain open. See the [16×16×32 cantilever report](benchmarks/3d-cantilever-16x16x32-q1-q2.md), [Q1/Q2 32-cube report](benchmarks/3d-q1-32cube-refinement.md), and [Q2 32-cube report](benchmarks/3d-q2-32cube-refinement.md). These fixed-density comparisons are not convergence certificates.

**Exit gate.** Both physics pass the large CPU gate in both dimensions on assembled and matrix-free iterative paths, with valid option coverage and recorded resources. Treat a missed common budget for any required conformal NAND switch as a scale defect to fix before closing the gate. Classify reference solvers and later research variants by measured limits and state the settings and sizes used. Reject incompatible requests before allocation with a diagnostic that names the conflicting settings. Keep numerical acceptance checks identical when a solver or backend is substituted for the same discrete problem.

**Production portable heat scale checkpoint.** The 512×256 and 40³
Serial/CUDA pilots and 20-update runs passed resource, residual, volume and
parity gates. The fixed-budget results and overlap caveat are recorded in
[the production scale report](benchmarks/production-portable-heat-scale.md).
Elasticity and broader switch coverage remain separate gates.

### 3. Extend realization to 3D and heat

**Current Stage 3 increment.** Standalone Python APIs now read regular 3D hexahedral VTU density fields, retain cells where density is greater than or equal to the selected threshold, extract grid-aligned whole-voxel STL surfaces, and write a versioned 3D realization record. Synthetic checks cover threshold ties, orientation, watertight and vertex-manifold topology, non-manifold edge/point contacts, separate components, and volume. The 64×32×32 matrix-free density exported at threshold 0.5 to a validated 26,184-voxel STL in 1.895 s at 182,738,944 B peak process RSS. Case/CLI integration and support/load attachment preservation now work for generated 3D elasticity cantilevers; the checked-in 16×16×32 realization case validates this end to end. Its exact clipped traction patch now applies a −0.04 resultant independent of boundary-cell width. The reproducible 15-update CPU run ends at compliance 0.145779, volume 0.4, and the 0.1 move limit. Threshold 0.48 yields 3,348 density-selected voxels plus 320 support cells; the 3,668-voxel STL is watertight, vertex-manifold, and volume-consistent. Independent CG-Jacobi solid reanalysis uses 15,498 DOFs and reports compliance 0.107967, applied force −0.04, relative free residual 7.73e-11, and force imbalance 8.41e-11. This is a fixed-budget reference, not a converged design; the [full clipped-traction and solid-verification report](benchmarks/3d-clipped-traction-realization.md) records the threshold behavior and reproducer. Heat realization now supports case-selectable finite sink patches: a 24×16 2D case retains four center-edge sink cells, and a 12×12×12 3D case retains a 6×6 patch on x_min. Both run on CPU Serial and CUDA design kernels, pass independent solid-only reanalysis, and have matching objective histories. Relative heat imbalance is 2.9e-15 in 2D and 7.0e-15 in 3D; these four-iteration integration checks are not converged designs. The existing 80×80 centered-sink adaptation and 3D full-face case remain available. Named additive axis-aligned heat-source regions are selectable in cases for both 2D and 3D and pass CPU/CUDA realization checks. Larger heat-realization cases and academic qualification remain open.

1. Extend the case-controlled 3D elasticity realization already implemented. Compare marching tetrahedra/cubes with the verified whole-voxel export for subcell surfaces; specify cell-to-continuous-field interpolation, domain closure, tie handling, and nominal, eroded, or dilated field selection. Localized additive box heat sources and finite 2D/3D sink patches now flow through optimization and solid-only reanalysis. Add richer source/sink tag inputs; validate thin connections and holes.
2. Add explicit smoothing, small-component and hole controls, and minimum-feature checks. Report geometric deviation and area/volume changes for each operation. Validate exported meshes for self-intersections, orientation, and watertight manifold topology. Add a documented CAD adapter for a single solid and retain the validated mesh artifact if the adapter reports a conversion failure.
3. Generate independent conforming analysis meshes for the extracted surfaces. Compare density, grid-aligned solid, and independently remeshed solid results, including mesh refinement, reactions or heat balance, response and constraint changes, and realized volume. Test a larger export and reanalysis with resource reporting. Bound extraction memory by surface and mesh data size and use the Stage 2 resource protocol for applicable output switches.

**Exit gate.** Each physics/dimension pair has a reproducible density-to-solid export and a sharp reanalysis with documented tolerances. CAD support and performance envelopes are backed by recorded examples.

The 40³ portable heat result now exports a validated 17,988-voxel solid
and independently remeshes to 42,073 tetrahedra. Heat balance passes and
grid/remeshed compliance differs by 0.4234% and 0.3145% on two levels. The
next refinement exceeded the 100,000-tetrahedron cap. Resource measurements
and the refinement limit are recorded in the [large heat realization report](benchmarks/large-heat-realization.md).

### 4. Expand conformal inputs, design and nondesign domains, materials, responses, and optimizers

1. Uniform structured h-refinement is available through `mesh.refinement_level` for generated rectangles and boxes. It doubles subdivisions along every active axis per level, preserves physical filter radii and normalized load/source regions, reports effective subdivisions, and preflights cell budgets in both the Python runner and compiled CLI. Small CPU/CUDA checks cover elasticity and heat in 2D and 3D; they establish wiring and backend parity, not convergence. A first Gmsh input foundation inspects ASCII MSH 2.x/4.x meshes, maps named physical groups, checks node references and unmapped or empty groups, supports dimension/required-group preflight, and reports corner-linearized domain measures for small 2D/3D fixtures with a 128 MiB default input cap. Fixed-density 2D Q1 heat and elasticity references import named linear-quadrilateral meshes in MSH 2.2 and 4.1 and match equivalent generated responses. **A first imported optimization path is now implemented:** for 2D Q1 NAND heat volume-to-sink with OC or MMA and assembled operators, regular uniform axis-aligned quadrilateral cells in MSH 2.2/4.0/4.1 map physical cell groups to design, nondesign solid, and nondesign void roles. Complete named cell and boundary group maps are required; one mapped boundary group supplies the Dirichlet sink. The imported case still uses its structured two-field filter. A separate point-list radial filter now supports active-cell centers and measures in 1D/2D/3D, with a CSR neighborhood graph, exact transpose, one-field sensitivity operation, and identity mode; focused Serial/CUDA tests cover L-shaped 2D, volume-weighted 1D, and 3D fixtures. A first imported Q1 elasticity optimization API now runs plane-stress SIMP/MMA on the true-notch L-bracket with the point filter and active-domain volume; Serial/CUDA finite differences check objective and volume derivatives. Its normal case file and runner now archive the resolved configuration, JSON metrics, 101-row iteration history, and 1,024-row density CSV in deal.II active-cell order. The 100-update Serial/CUDA run is backend-consistent but stops at the iteration limit. A first true-notch imported density-to-STL realization now preserves named support/load cells and the missing notch; independent sharp-solid reanalysis and a fixed-physical-filter 40×40/80×80/160×160 study remain open. See the [L-bracket optimization report](benchmarks/l-bracket-optimization-smoke.md) and [active-cell filter report](benchmarks/active-cell-density-filter.md). A 3×2 imported heat case completed four OC updates on Serial and CUDA with identical role counts (2/2/2), volume 0.5, and CPU/CUDA objective histories agreeing within 2.85e−14; objective decreased from 308.712743 to 191.505095. This is importer/role/backend integration evidence only. Arbitrary unstructured, triangular, curved, nonuniform, or refined imported meshes, multiple material IDs, nonuniform or multiple heat sources, per-case sink overrides, response constraints, and transfer through realization remain unsupported. See the [imported heat role report](benchmarks/gmsh-heat-optimization-domain-regions.md), [inspector report](benchmarks/gmsh-mesh-inspection.md), [fixed heat report](benchmarks/gmsh-fixed-heat-reference.md), and [fixed elasticity report](benchmarks/gmsh-fixed-elasticity-reference.md). Generated-mesh heat inputs accept case-relative sampled CSV grids in 2D and 3D, at the top level or per heat load case, using bilinear/trilinear interpolation with a 4,096-sample cap; each source is archived independently and the 2×2×2 single-source Serial/CUDA histories match to 1.1e−14. See the [sampled-source report](benchmarks/sampled-heat-source-3d.md) and [multi-load report](benchmarks/sampled-heat-load-cases.md). A generated 20×20 MSH 2.2 true-notch mesh and fixed-density import smoke verify 256 active cells, 0.64 m² area, the named 0.05 m load segment, and −200,000 integrated load; the fixed-density importer supports plane stress and plane strain. Next expose the imported elasticity optimization through the case schema and runner, add result export and realization, then run higher-budget and fixed-physical-filter 80×80/160×160 comparisons. Broaden imported boundary, load, source, and material contracts beyond the current uniform Q1 slices, and generalize inputs with explicit units, frames, interpolation, and out-of-domain behavior. Q2 works with assembled and generic FEValues matrix-free operators for supported heat and cantilever elasticity cases in 2D and 3D; native deal.II `matrix_free_cpu` remains Q1-only. Add local h- and hp-refinement with conservative transfer of density fields, passive regions, filter scales, and optimizer state.
2. Extend the [domain and material region contract](#domain-and-material-region-contract). Generated rectangles/boxes and the initial structured 2D Gmsh heat slice now support design, fixed-solid, and keep-out roles. Named material tables support generated 2D heat and elasticity regions with a shared elastic Poisson ratio. Next generalize imported cell regions and boundary/load/source tags, extend material tables to variable Poisson ratios, and carry roles and materials through realization and solid reanalysis.
3. **Make problem setup reusable and approachable.** Define named, reusable case components for mesh, supports, loads/sources, materials, design/nondesign regions, objective, and constraints. Add starter templates for common elasticity and heat problems, then allow cases to override only the values they need. The first `topd2 validate --explain` report now exposes the selected optimizer limits. Extend it to resolve units and coordinate conventions, list all selected model capabilities, and identify incompatible choices before mesh allocation. Keep the resolved case self-contained so another researcher can reproduce a run without editing physics code or relying on hidden defaults.
   The [reusable component guide](cases/templates/README.md) now covers section files, nested overrides and relative asset paths. Heat and elasticity starters pass Serial/CUDA integration checks; see the [report](benchmarks/case-components.md). The validation explanation now lists the selected model, effective subdivisions, units and coordinate conventions alongside optimizer capabilities. Focused tests cover generated heat and elasticity and regional volume conventions. Special local-transfer validation remains a separate interface.

4. **Support independent boundary conditions and constraints per load case.** Implement the [load case requirements](#load-cases-and-constraint-scope) for elasticity and heat. Current coverage is narrower. Named, positively weighted vertical-traction cases are supported for 2D and 3D elasticity cantilevers; additive heat-source cases are supported for 2D and 3D volume-to-sink heat problems. Each state is solved sequentially using the shared design and the boundary data resolved for that case. Per-case compliance/thermal compliance is reported; weighted-sum responses and sensitivities are accumulated, while heat worst-case aggregation selects the maximum response and matching sensitivity (first declared case wins exact ties). Regularization is added once and the volume update is shared. Matched CPU/CUDA integration runs pass aggregate-output, design-change, and backend-parity checks; finite-difference directional-gradient checks pass for elasticity and both heat aggregations on both backends. For heat, the weighted 24×16 and 8×6×4 runs completed five and three outer iterations; new worst-case runs match the maximum of their per-case responses on CPU and CUDA. These are wiring and derivative evidence, not converged or academic comparisons. Heat cases now support optional per-case x_min sink patches in 2D and 3D while retaining the shared top-level sink as fallback. Heat-case weights must remain positive and normalized, but are ignored for worst_case. A first independent response inequality is now implemented for 2D/3D heat: MMA minimizes thermal compliance with a named-region mean-temperature upper bound plus the volume bound, using the mean-temperature adjoint and scaled constraint residuals. One load case is currently supported for this combination. The checked cases match CPU/CUDA to near roundoff; the 16³ CPU run completed 60 updates in 9.64 s of optimizer-loop time at 318 MiB peak RSS, but remains a fixed-budget gray design. Next broaden case-specific boundaries and response constraints across responses, load cases, and optimizer families. Compute the design-volume constraint once regardless of case count. Measure state/adjoint memory and solve cost, then compare matched converged cases.
5. **Add a response catalog for objectives, constraints, and metrics.** Keep the selected objective separate from a list of inequality constraints. The first independent inequality is a named-region mean-temperature upper bound for heat, implemented alongside volume in MMA for single-load 2D/3D NAND cases. Extend objective/constraint selection to elasticity max stress with von Mises or selected maximum/minimum principal stress, displacement magnitude at a point, and displacement projection onto a user-supplied direction at a point. Each response can be selected as an objective or as a bounded constraint with declared units, coordinates, and scaling. Expose physical volume and volume fraction as metrics and constraints, alongside the existing volume bound. Use shared state/adjoint interfaces to calculate each response and its derivative. Define how to approximate maximum stress within a case separately from any optional aggregation across cases. The [2D/3D L-bracket reference](benchmarks/l-bracket-stress-reference.md) now tests a fixed-region stress aggregate and its adjoint on true-notch meshes. Native 2D plane-stress integration now has a bounded pilot. A bounded native 3D true-notch pilot now passes independent response and
gradient checks and completes 100 feasible, iteration-limited updates.
The 3D pilot now also accepts principal-stress bounds. Broader 3D case-file integration and refinement qualification remain open. Reject unsupported or ambiguous combinations during validation.
6. **Make optimization methods selectable through capability-declared adapters.** OC currently accepts one volume inequality. Classic BESO remains selectable for single-load 2D elasticity cantilevers with one volume bound; it uses binary sensitivity-per-volume ranking, a discrete cell-change budget, sensitivity smoothing, and passive clamp/load attachment cells. `BESO_CONNECTED` is a distinct experimental option for the same supported case and mapping restrictions. It retains one four-neighbor component and mandatory attachments, grows from the connected frontier, and respects a 2% per-update flip budget and target cell count. Serial and CUDA optimizer tests pass. Matched 64×32 and 512×256 screens establish those update invariants, but **BESO is not yet fully qualified** because fixed-volume iterations do not establish convergence and realized-solid metrics still show a width/response tradeoff. The density-weighted filtered connected design is the preferred, visually coherent reference; no-filter and local-volume experiments are separate weaker alternatives. Keep the results labeled experimental until convergence and solid-response gates pass. The 64×32 and 128×64 screen is archived in [the BESO small-grid quality report](benchmarks/beso-small-quality-screen.md). At 128×64, connected BESO has one component, no cells in ≤10-cell islands, compliance 2.53385, and perimeter/solid 0.394 after 120 updates; classic BESO has 14 components. Doubling the connected filter lowers perimeter/solid to 0.327 but raises compliance 19.6%. OC/MMA with SIMP p=3 stop with 0.333/0.335 gray fraction, so their raw responses are not directly comparable to binary BESO. The screen also found and fixed the connected update's raw-score versus temporally smoothed-score inconsistency; its new regression passes CPU Serial. The new optional BESO rate schedule and exact-volume stability window are implemented for the supported 2D cantilever path. A 16×8 control case stopped at update 52 after five unchanged exact-volume updates. Matched 128×64 runs decayed the rate from 2% to 0.1%; after 300 updates the perimeter/solid measure fell 23.4% (0.39438 to 0.30220) and compliance fell 4.6% (2.53385 to 2.41840), with one component and no tiny islands. The design still changes at update 300, so convergence and topology qualification remain open; a 240-update trajectory also showed objective oscillation. A 400-update follow-up capped at one swap per update still missed its stability window and left perimeter/solid essentially unchanged (0.304 vs 0.302), so rate decay alone is not a quality fix. The BESO history term now averages the current and immediately previous raw filtered sensitivities instead of recursively averaging prior smoothed scores. A matched 64×32 run lowers compliance 7.2% and perimeter/solid 27.1%; the 128×64 rerun raises compliance 6.7% and leaves perimeter/solid 0.8% higher, so the change is not a topology-quality fix. Both remain unqualified. Independent target-volume evolution, pair-swap budget, and maximum-addition controls are implemented and covered by CPU/CUDA unit checks. A matched 64×32 pilot reaches 40% at update 88; relative to fixed-volume control it lowers compliance 18.5% but raises perimeter/solid 17.6% and late response oscillation. A 0.5% addition cap reduces late response range from 0.323 to 0.011 and slightly lowers compliance, while the field remains coarse and changes at the 180-update cap. This is an explicit quality failure, not a BESO pass. Keep BESO experimental. `BESO_CONNECTED` now rejects local 2×2 checkerboard edits that create point contacts and non-manifold boundaries. The targeted regression passes on CPU and CUDA. A 128×64 rerun exports a watertight, attachment-preserving STL and passes independent solid reanalysis. At exactly 3,276 retained cells, solid compliance is 2.67064 for BESO, 2.41121 for OC, and 2.40877 for MMA; the BESO p90 member-width proxy is 19 cells versus 15. The earlier point-contact field could not be realized. Manifold validity is established, but response, thick junctions, and the 120-update cap leave the quality gate failed. A matched 128×64 fixed-volume screen now exposes independent swap and addition controls: a 0.2% swap budget improves equal-volume solid compliance (2.67064 to 2.41883) and p90 width proxy (19 to 15 cells), while perimeter per solid cell rises from 0.30159 to 0.31258. A 0.5% addition cap does not reduce the width tail. Two 500-update runs remain move-bound; a four-update swap tabu trial does not resolve cycling. These controls are useful diagnostics, not a topology-quality or convergence pass. A matched filter-radius sweep at 128×64 shows that lowering the sensitivity-filter radius from 0.075 to 0.050 m reduces the p90 width proxy from 15 to 7.1 cells, but worsens realized compliance from 2.41883 to 2.59362 and perimeter/solid from 0.31258 to 0.41880; radius 0.070 gives no width improvement. The response/feature tradeoff remains unresolved. A matched 128×64 sensitivity-filter comparison found that identity/no filtering produces a highly branched field: equal-volume solid compliance rises from 2.41324 to 2.64171, p90 width falls from 15.0 to 6.2 cells, and perimeter/solid rises from 0.31258 to 0.70147. Keep density-weighted filtering as the visually coherent reference. The unfiltered alternative is the one with the visibly branched, degraded topology; broader BESO qualification remains open for convergence, move behavior, and realized-solid metrics. See [the BESO filter-choice report](benchmarks/beso-sensitivity-filter-choice.md). A KS-aggregated local-volume prototype now exposes an attachment-aware bounded multiplier and activates after target volume. On matched 64×32 CPU runs, a 0.65 local-fraction target remains at 0.879 with a 10.3% solid-compliance cost under the weak dual step; the stronger step reaches 0.835 but costs 76.7% and worsens p90 width. The weak-step CUDA repeat matches the CPU binary field and multiplier history. This verifies wiring only: the local bound is not met and BESO remains unqualified. See [the local-volume controller pilot](benchmarks/beso-local-volume-constraint-pilot.md). Do not tune this bound further yet. A direct-reanalysis probe and warm-started Jacobi-PCG candidate-state estimate now cover five exact-volume states and eight legal swaps per state on the 64×32 case. The first state is development data; four later states are held out. At a 40-step cap, held-out sign accuracy is 56.25%, mean within-state Spearman is −0.202, and mean top-candidate regret is 0.013562. A 160-step CPU follow-up lowers the largest held-out residual from 0.1104 to 0.0196 but sign accuracy falls to 43.75% and regret remains 0.013148. The raw first-order change has 84.38% held-out sign accuracy and mean regret 0.002609, though its magnitude errors remain large. Do not use either CG estimate to guide moves. The probe leaves the regular optimizer trajectory and solid unchanged; CPU/CUDA candidate pairs match. Keep the density-weighted filter as the selected, visually coherent reference; the matched no-filter alternative has worse realized compliance and perimeter. Next implement the finite-variation method from an explicit derivation and test it on held-out states before considering estimator-guided moves, preserving exact volume, attachment, connectivity, and manifold gates. See [the one-state method report](benchmarks/beso-finite-change-swap-screen.md) and [multi-state validation](benchmarks/beso-cgm-multistate-validation.md). Keep the local-fraction feature-size prototype experimental; calibrated maximum-length-scale BESO is a separate task ([Qiu et al., 2022](https://onlinelibrary.wiley.com/doi/abs/10.1002/nme.6874)). A longer tabu tenure also exposed a false unchanged-design stop while swaps were blocked; stability now waits until active tabu entries expire, verified by a 16×8 smoke case that reached its iteration cap rather than false stability. This corrects reporting, not topology quality. The connected-BESO path now also selects the lowest-compliance exact-target-volume design visited during a cycling run, re-evaluates it, and records its selected iteration. In the 300-update, 20-tenure case, this selected update 192 over the worse terminal state: equal-volume solid compliance is 2.40742 versus 2.41883 for the 120-update swap-budget run, with p90 width unchanged at 15 cells. It remains move-bound and visually almost unchanged. Exact binary-state cycle detection now stops repeated connected-BESO designs and returns the best exact-volume state seen. The matched 128×64 CPU/CUDA runs found the same four-update cycle (updates 179–183), selected update 113, and emitted identical binary fields; the stop saved 317 updates versus the 500-update cap. The selected solid compliance is 2.41324, while p90 width remains 15 cells and topology is nearly unchanged. This recognizes cycling and saves work but is not a convergence or quality pass. The local-volume prototype replacing the fixed score-range penalty is implemented, but its 64×32 pilot misses the 0.65 bound (final maximum fractions 0.835–0.879) and degrades realized compliance by 10–77%; retain it as an experimental failure. The assembled-Q1 Woodbury finite-variation diagnostic matches direct reanalysis on both 64×32 and 128×64 density-weighted cantilevers. On the larger 128×64 case, 16 held-out swaps across two exact-volume states have 100% sign and rank agreement, zero top-candidate regret, and maximum absolute error 1.56e-10; CPU and CUDA-selected candidate pairs and realized STLs match. The estimator remains diagnostic-only and does not guide moves. The 55-update realization has one component and a watertight STL but solid compliance 3.094 and a p90 member-width proxy of 21 cells, so it does not pass the quality gate. This validates one larger mesh, not BESO topology quality: an exploratory density-weighted multi-start screen now compares three connected random seeds at 128×64: all retain 3,276 cells, have one component and watertight STLs, and yield solid compliance 2.971–2.991; seed 17 matches across CPU/CUDA-selected runs. A 300-update follow-up with a five-update exact-design stability window now reaches the cap for all three seeds. The best visited states have solid compliance 2.962–2.971, remain connected and watertight, but the 21-cell p90 width persists and none met the stability window; convergence and quality gates remain open. See [the 300-update report](benchmarks/beso-connected-random-multistart-128x64-300.md). Keep the density-weighted filter selected; unfiltered BESO remains the degraded visual comparison. See [the multi-start report](benchmarks/beso-connected-random-multistart-128x64.md). See the [64×32 report](benchmarks/beso-woodbury-multistate.md) and [128×64 validation](benchmarks/beso-woodbury-128x64.md). See [the cycle-detection report](benchmarks/beso-cycle-detection.md). See [the filter-radius report](benchmarks/beso-filter-radius-screen.md). Do not infer quality from connectivity or STL validity alone. See [the manifold and solid comparison](benchmarks/beso-connected-manifold-and-solid-qualification.md) and [the rate-decay screen](benchmarks/beso-rate-decay-screen.md). Freeze convergence, attachment, connectivity, volume, island, member-width, and solid-reanalysis gates before scaling BESO back to 512×256. See [the large connected BESO report](benchmarks/beso-connected-512x256.md). BESO variants require identity or one-field sensitivity mapping, linear SIMP (p=1) or RAMP (q=0), no regularization, and minimum density zero; target volume rounds down to whole-cell volume and equal-score ties resolve by cell index. MMA supports up to two inequalities: volume plus a differentiable mean-temperature upper bound for heat, or a signed point-displacement projection upper bound for 2D NAND cantilever compliance with assembled operators and the density-weighted two-field filter. The Q1 16×8 displacement case and filtered adjoint derivative pass CPU/CUDA integration checks; bound 50 fails the current constrained-MMA feasibility gate while bound 60 succeeds. This narrow response path is internal evidence, not literature qualification; see [the displacement report](benchmarks/displacement-constraint-cantilever-2d.md); `topd2 validate --explain` exposes its constraint kinds and limit, while C++ dispatch preflights each request. OC and MMA accept continuous density, require gradients, and support NAND only; both BESO variants accept binary single-volume 2D cantilever cases only.
7. Verify each new choice against the common scale protocol. Test response values and directional derivatives for each physics and dimension, compare per-load and aggregated values against fixed-design references, and measure the cost of storing or recomputing multiple state and adjoint vectors. Run end-to-end cases for (a) a response objective with a volume constraint, (b) a mechanical response constraint with compliance objective, (c) multiple load cases with an aggregated objective, and (d) the independent A/B limits below. Hold other options fixed during operator/backend comparisons. Add an elasticity case with fixed attachment pads, a keep-out, and two elastic materials, plus a heat case with fixed conducting and insulating regions and a conductivity interface. Verify masks, volume budget, and material IDs through realization and reanalysis.

**Exit gate.** A new common problem can be assembled from reusable, documented case components without changing physics source. Both physics use case-file inputs for geometry, design and nondesign regions, material properties, multiple load/source cases, objective responses, response constraints, and volume metrics. At least one mechanical response is exercised as an objective and as an inequality constraint, and at least one case demonstrates a changed design under multiple loads. The A/B example below must pass with distinct supports and both limits independently verified on the same final design. Numerical checks cover generated and imported cases; unsupported optimizer/response/load combinations fail before solving; compatible choices have measured scale coverage.

A density-weighted connected-BESO refinement screen now compares a 256×128 baseline with an optional 24-cell physical-width ranking term (0.1875 m) at the same 0.075 m filter, target volume, load, and move budget. At equal 13,107-cell volume, the p90 width proxy falls 31→23 cells and solid compliance rises 2.08%; perimeter rises 27.2% and boundary loops increase 5→11. Both whole-cell STLs are connected and watertight, and both solid residuals are below 2.9e-10. A CUDA replay of the width-penalty case passes history parity and selects the exact CPU binary field; its solid compliance differs by 3.87e-13. Both CPU runs stop at the 120-update cap, so this remains a tradeoff screen, not a quality pass. Keep the density-weighted filter selected and the width penalty experimental/off by default; see [the refined-grid BESO report](benchmarks/beso-width-refinement-256x128.md). The feature-width gate still needs convergence and another refinement level.

#### Load cases and constraint scope

**Stage 4 acceptance example.** Minimize compliance under A with one shared volume budget. Solve both cases at every design evaluation. B contributes only a constraint.

| Case | Boundary conditions and load | Required limit |
| --- | --- | --- |
| A | Clamp the left edge and apply downward traction on the right | Maximum von Mises stress in region R ≤ allowable stress |
| B | Clamp the bottom edge and apply lateral traction on the top | Displacement magnitude at point P ≤ allowable displacement |

Check stress only in A and displacement only in B. Either violation makes the design infeasible. A margin in one case cannot offset a violation in the other.

- **Compose cases by name.** Allow each case to reuse or override supports, prescribed values, loads, sources and sinks. Resolve and display the effective boundary conditions before solving. Allow different free degrees of freedom per case. Reuse a factorization only when the constrained operators match.
- **Bind limits independently.** Let users assign zero, one or many named constraints to a case. Each can specify its own response, point or region, direction where relevant, bound, units and scale. Allow the same response with different limits in different cases. A reusable limit targeting several cases produces one inequality per selected case. Evaluate design-only bounds such as volume once.
- **Choose the objective separately.** Allow a single response or an explicit aggregate over selected compatible responses. Objective weights never scale or disable constraints. Only combine constraints across cases when the user explicitly requests an aggregate and specifies its inputs and rule.
- **Verify each inequality.** Report case and constraint names, value, bound and residual. Compare each A/B value and design gradient against an isolated solve and directional differences. At fixed design, change only B’s support and verify A’s result is unchanged. Reorder cases and check that bindings survive. Reject unknown case names and unsupported constraint sets before solving.

### 5. Qualify device-resident conformal NAND

1. Prototype the heat operator using the pinned deal.II portable matrix-free examples, then extend to elasticity and constrained operator application. Compare actions, adjoints, preconditioner behavior, residuals, and response values against the CPU path. See [deal.II tutorials step-64 and step-104](https://dealii.org/developer/doxygen/deal.II/Tutorial.html).
2. Keep state and operator data resident during repeated solves. Move repeated interpolation, response reductions, and sensitivity work where profiling shows value. Measure remaining host work, transfers, setup, and steady-state solve time.
3. Apply the Stage 2 switch manifest and large cell counts on the GPU. Declare the GPU model and VRAM/time budget before the sweep, then record host RSS and device peak. Record run settings and reproducible parity limits. Evaluate MPI scaling once single-node measurements identify a need and the dependency stack supports it.

**Exit gate.** Both physics run on the device-resident conformal path and meet the CPU parity tolerances. CPU and GPU capability entries show measured size and option coverage.

**Production portable elasticity checkpoint.** Generated Q1 cantilevers now
use the portable elasticity operator in 2D plane strain and 3D. Small Serial
and CUDA cases agree with assembled references. Twelve production switch
stacks per backend pass the [comparison screen](benchmarks/production-portable-switches.md).
The state and sensitivity path still includes host work. Large elasticity
qualification and remaining switch combinations are tracked separately.

**Elasticity scale checkpoint.** The 64×32×32 production portable pair
passed 20-update resource and parity checks. The 512×256 Serial pilot needed
3,000 CG iterations and projected beyond the 3600 s full-run budget, so its
paired full run was skipped. See the [scale report](benchmarks/production-portable-elasticity-scale.md).
A subsequent 2D compliance path now computes unit energies on the execution
space. Its performance is being checked with fresh pilots.

### 6. Implement and qualify SAND

1. **Foundation and bounded pilot integrated:** `Models/HeatSAND.hpp` and `.cc` provide a structured 2D heat full-space residual plus state/design Jacobian and transpose actions for Q1/Q2 and SIMP/RAMP. Serial and CUDA-enabled builds pass directional finite-difference and transpose dot-product checks. `SAND_SQP` is registered for bounded 2D Q1 heat cases (Serial assembled direct initialization/reanalysis, SIMP, identity density mapping, <=128 cells). `Models/HeatSANDOptimization.cc` optimizes density and temperature together, uses PDE residual equalities, volume and one optional named-region mean-temperature inequality, scales temperature variables, performs an initial NAND solve and independent final NAND reanalysis, and reports feasibility and KKT diagnostics. Trial restoration enforces the affine heat-state equality; bound-aware line search and duplicate-free active bounds preserve feasible steps. The reproducible 8×4 volume-only case converges at update 411 after active-inequality de-duplication, with compliance 10.3868, volume 0.400000, PDE residual 1.72e-15, independent NAND state gap 5.33e-15, and stationarity 9.70e-7. This supersedes the earlier 10.1130 run, whose active set accumulated duplicate inequality rows. A matched NAND/OC case reaches its 0.01 design-change tolerance at update 35 with compliance 11.1830 and volume 0.400000. A new 8×4 mean-temperature upper-bound fixture reaches feasibility at the 600-update cap: volume 0.400000, normalized temperature-constraint residual −0.703590, PDE residual 4.44e-16, and independent NAND state gap 5.77e-15. It stops at `iteration_limit` with stationarity 3.43e-5, so it is integration evidence, not optimizer convergence or quality qualification. Focused SQP, response derivative, config, and heat case checks pass. The bounded 2D Q1 heat cases verify heat integration. A first 8×4 plane-strain Q1 elasticity SAND_SQP case is now integrated and stops feasible/stationary after 225 updates; fixed-density deal.II/NAND reanalysis agrees in compliance to 4.33e-14 relative on 90 state DoFs. This is a coarse single-case response check. State/design Jacobian directions, transpose identities, and full-space KS stress response partials now pass on two generated meshes, while the named weighted-sum multi-load SAND path has one stationary 8×4 run with per-load NAND response gaps ≤1.1e−14. Per-load operator and packed optimizer callback checks now pass for two named loads. The two-load starts are stationary, while stress-constrained starts show sensitivity; robustness, larger tiers, and broader response support remain open; see `benchmarks/sand-elasticity-multiload.md` and `benchmarks/elasticity-sand-jacobian-actions.md`. The dense method remains Serial-only, capped at 128 heat design cells; elasticity now admits 128 design cells and 320 state DoFs per load, with 768 combined variables. An 8×4 elasticity SAND_SQP pilot now accepts a KS maximum stress inequality alongside volume. With the new 1e8 BFGS magnitude restart, it stops feasible and stationary after 1,679 updates (stress residual 2.00e−8, volume 0.4, PDE residual 1.60e−15, stationarity 7.679e−7) and matches independent NAND stress/compliance within 3.30e−15/2.52e−15 relative. The four-reset run reaches stationarity with 2.13% higher compliance than the no-restart baseline, so the result does not establish topology quality. The named weighted-sum multi-load path also has stationary runs from two nonuniform starts with independent per-load NAND checks; stress-start robustness and larger meshes remain open; per-load operator and packed optimizer callback checks now pass for two named loads. See `benchmarks/sand-elasticity-ks-stress-constraint.md` and `benchmarks/sand-elasticity-multiload.md`. The corrected heat 8×4 pilot records 77 variables, 45 equality rows, maximum KKT dimension 140, and separates equality-Jacobian, QP-solve, and feasibility-restoration times (0.373 s, 0.446 s, and 0.218 s respectively); its selected dense-matrix payload estimate is 443,760 bytes (excluding vectors, inequality Jacobian, and allocator overhead). An 8×8 five-update heat probe has 145 variables, 81 equalities, maximum KKT dimension 227, and 1,234,232 bytes of selected dense-matrix payload; it stops with stationarity 1.75e3. These meshes are diagnostic only, not a scale qualification. See `benchmarks/sand-heat-feasibility-restoration.md` and `benchmarks/sand-elasticity-independent-nand-reanalysis.md`.
2. **Narrow GCMMA case integration added:** `Optimizers/GCMMA.hpp` implements bounded updates with dynamic asymptotes, one exact linear volume inequality, actual-objective conservativeness checks, curvature retries, and state import/export. The case runner supports 2D SIMP elasticity cantilever compliance and 2D SIMP heat volume-to-sink thermal compliance, each with one volume bound, continuous density, identity or two-field density mapping, and no projection or regularization. Every conservativeness candidate triggers an actual finite-element analysis and is recorded in the linear-solve trace. Focused optimizer and both physics case checks pass on Serial and CUDA, including backend history parity. Broaden response, constraint, filter, physics, and dimensional support only through declared capability contracts and matched comparisons. Then integrate equality-capable classical optimizers on small assembled heat and elasticity cases, starting with SQP or interior-point and then trust-region methods where their derivative contracts fit; add matched NAND counterparts. Measure Jacobian storage and factorization or preconditioner work separately from PDE solves. Evaluate limited-memory Hessian treatment where supported. Compare compatible methods on matched problems.
3. Run matched cases at the reference tier and progressively toward the common large tier, testing several initial designs and rechecking final states independently. If full-space sparse factorization limits scale, evaluate reusable block preconditioning or matrix-free actions and reapply the Stage 2 protocol. Publish the measured SAND envelope and evidence required to qualify any additional combination at the common large tier.

**Exit gate.** A case file per physics can switch formulations, and both produce verified feasible results on the matched suite. Report the effect of the optimizer's system solve on achievable size, convergence, and memory.

**Current comparison evidence.** Four fixed-budget CPU Serial 80×80 uniform-source/centered-sink heat runs compare SIMP p=3 and RAMP q=2.4 at conductivity floors 0.001 and 0.025. The thresholded masks changed by 2.75–6.91% across floors and 3.53–3.81% across laws. All independent solid reanalyses have relative free residual below 2.7e-13 and heat imbalance below 1.3e-15. These 20-iteration runs hit the iteration limit and are not convergence or optimizer-ranking evidence; see the [archived comparison](docs/results.html#heat-floor-comparison).

### 7. Verify implicit geometry, then evolve sharp interfaces

1. **Geometry-only level-set input and cut-cell preview added:** `Geometry/ImplicitCircle2D.hpp` defines a circle signed-distance field, exact inside/outside/cut classification, and analytic circle/rectangle area fractions, including circles fully enclosed by a cell and tangent/boundary cuts. `Geometry/SampledLevelSet2D.hpp` accepts row-major nodal signed-distance samples on explicit bounds and supplies bilinear value/gradient queries, cell classification, midpoint-sampled negative fractions, and deduplicated edge crossings. `Geometry/CutCell2D.hpp` returns per-cell classifications and zero-node masks, straight interface segments with an asymptotic saddle decider, explicit zero-contact/ambiguous/unresolved statuses, two-point segment quadrature, and a separately labeled midpoint area estimate. A dedicated `cut_cell2d` CTest checks local measures, segment orientation, quadrature, zero contacts, saddle connectivity, scale invariance, and invalid queries. `Geometry/CutCellDomain2D.hpp` builds a row-major active-background-cell map and a globally stitched implicit-interface segment graph with a dedicated tag and component diagnostics; ambiguous cells are rejected. The manufactured Q1 heat fixture consumes caller-supplied sampled fields, verifies deal.II/preview classification, and selects embedded and exterior Dirichlet conditions by tag. A sampled ellipse with varying Nitsche data solves on 223 DoFs with L2 error 1.79083e−3. A 12-case 16²–48² placement screen reaches minimum represented cut fraction 5.80e−6 with no empty quadrature; a six-case 64×64/96×96 extension reaches minimum cuts of 5.08e−5 and 9.999e−5 with maximum CG counts of 35 and 47 and heat-balance errors below 7.1e−14. A clipped-circle case selects the `x_min` face (tag 10), measures 0.989891 units, balances heat to 1.62e−12, and changes response when that face is left unselected. This remains a validation fixture: per-tag scalar or nodal exterior temperatures are available for fixed-density heat case loading, while multiple embedded-interface tags, sampled-domain heat optimization, larger placement screens beyond 192×192, and cut-elasticity conditioning/optimization remain open. The fixed-density sampled-heat reference now has a case-file entry point. A manufactured cut-elasticity operator check is now available. The fixed-density case boundary contract now covers scalar and nodal temperatures on selected clipped exterior tags. Next compare scalable preconditioners on the 192×192 cut operator, then advance sampled-domain optimization and cut-elasticity support. See [deal.II tutorial step-85](https://dealii.org/9.7.0/doxygen/deal.II/step_85.html).
2. Run density NAND on fixed cut domains. Include cut volumes in the volume constraint, verify filter and volume derivatives near boundaries, and compare with a conformal mesh using the same physical boundary patches. Scale the fixed-domain solve and publish its preconditioner and operator requirements.
3. Add a 2D evolving interface initialized from analytic geometry or the Stage 3 density contour. Verify shape derivatives, update control, hole seeding, reinitialization, and volume conservation. Reuse independent conformal reanalysis at several resolutions. Measure this path separately and document which implicit variants expose derivatives to SAND.

**Exit gate.** Both physics have verified fixed-domain implicit optimization and conformal comparisons. The 2D sharp-interface update passes its derivative and volume checks and has independent reanalysis evidence.

### 8. Finish benchmark coverage and release evidence

Give each case a manifest with provenance, boundary and load definitions, objective and constraints, mesh and filter settings, initial design, run configurations, metrics, and tolerances. Record whether the setup reproduces a published benchmark, adapts one, or uses an internal reference. The [manifest template](benchmarks/benchmark-manifest.md) and [schema](benchmarks/benchmark-manifest.schema.json) define these fields; the [example](benchmarks/benchmark-manifest.example.json) fills them in for the archived cantilever suite entry. The [manifests/](benchmarks/manifests/) directory now holds one manifest per suite case (16 total), generated from the archived 2026-12-16 suite run and checked against the frozen index by `tools/validate_benchmark_manifests.py`; none is a `reproduction`.

| Group | Planned runnable optimization cases |
| --- | --- |
| Elasticity, 2D (7) | End-loaded cantilever, half MBB beam, full MBB beam, L-bracket, bridge deck, two-load cantilever, displacement-constrained cantilever |
| Elasticity, 3D (2) | Prismatic cantilever and bridge slab |
| Heat conduction, 2D (5) | Square with a finite narrow edge sink, two-sink square, square with localized hot spots, L-shaped conductor, and a named-region mean-temperature objective/upper-bound constraint |
| Heat conduction, 3D (2) | Cube with a localized sink and cube with a cooled face |
| Mesh and formulation variants | Circular cutout in a loaded plate, curved thermal domain, evolving interface cases for both physics, matched NAND/SAND runs, and CPU/GPU repeats |

**Coverage status:** The [academic benchmark crosswalk](benchmarks/academic-benchmark-coverage.md) maps all 16 targets to current case inputs, evidence labels, and remaining gaps. The 16 entries are academic benchmark targets, not current capabilities. The 2D two-load cantilever has an exact clipped-patch implementation, independent per-load/weighted Q1 checks on the 24×12 and 120×60 grids, and a refined matrix-free CG-Jacobi run that reaches its 0.01 design-change stop. It remains a literature-inspired adaptation; a cited source setup and additional topology-sensitivity evidence are still missing. See [the reference report](benchmarks/multiload-cantilever-reference-2d.md). The current 28-case small-mesh CPU/CUDA option matrix checks integration and parity (28 Serial, 26 CUDA, 26 matched histories, two expected CPU-only skips), including on-the-fly filter storage for each physics/dimension pair, but does not count as a literature benchmark suite. A standalone Q1 heat solver now independently checks the uniform initial field and one archived optimized density field for the supported 80×80 center-sink adaptation; see [reference results](benchmarks/heat-uniform-square-center-sink-reference-results.md). This is one PDE-response reference, not reference coverage of the 16-problem suite. Current examples cover generated cantilevers, half-MBB, a candidate full-domain MBB-style adaptation with a checked center load and support reactions, full-face and finite localized heat sinks in 2D/3D, additive localized box sources in 2D and 3D, a named-region mean-temperature objective, and an independent mean-temperature upper-bound constraint for thermal-compliance optimization in 2D and 3D. The full MBB candidate now has 60×20 and 120×40 refined optimization runs, independent Q1 density-response checks, and CPU/CUDA-verified threshold realization plus solid reanalysis at 60×20. It remains an internal adaptation; matching a cited published setup and demonstrating mesh convergence at fixed physical filter scale remain open. L-bracket and bridge geometries, broader response constraints, and multi-load response constraints still require model/input work. Finite sink patches and the new response constraint have integration coverage but need larger refined and academic qualification. The 2D centered-sink heat case remains an inspired adaptation, not a reproduction; its two fixed-field response comparisons do not change that label. Treat the cantilever and half-MBB as literature-inspired implementations until load definitions and numerical conventions match the cited references exactly.

The two-sink square now has a bounded 24×16 2D heat NAND/OC integration case for two disjoint finite left-edge sinks. Both sink attachments survive realization and a solid-only solve balances total generated heat to 4.01e-14 relative error. This is an internal diagnostic, not literature qualification: the eight-update optimization is fixed-budget, per-sink discrete reactions are 0.38541667 each and sum to the global reaction; CPU Serial and CUDA Kokkos-design runs match objectives within 8.88e-15, and a connected 0.2 threshold retains 77.08% area against a 40% design target. Multi-sink SAND, refined-grid evidence, and volume-qualified realization remain open. See [the diagnostic report](benchmarks/heat-two-sinks-2d.md).

The localized-hot-spot entry now has simultaneous two-region full-density Q1 references at 24×16, 48×32, and 96×64 (425, 1,617, and 6,305 DoFs). Independent NumPy and deal.II responses agree within 2e-13 at each level; total generated heat is 1.375 and discrete sink reactions balance within 1.1e-12. CPU Serial and CUDA Kokkos-design histories match exactly at all three sizes. Compliance increments shrink from 1.8845% to 0.9250%, but this ladder does not establish convergence. This is internal verification, not a literature reproduction or optimized topology. Raw cellwise Q1 boundary-gradient integration remains 15.9% below the weak-form reaction on the finest grid; local sink flux is not qualified until recovery/equilibration. See [the reference report](benchmarks/heat-two-hotspots-2d-reference.md).

The L-shaped heat target now has a 32×32 conformal MSH input with 768 active Q1 cells and 256 explicit notch voids. It applies the cited 100 W/m² inward flux to the lower-right 0.5 m edge, with no volumetric heat source, and has a 40-update filtered SIMP/OC run on Serial and CUDA design backends. Objective histories differ by at most 5.18e−9 (4.20e−14 relative); final density fields agree exactly. A 91%-of-baseline central-region KS cap is feasible through staged 40-update raw-design warm starts. Independent Q1 response and all 768 conductivity sensitivities match the application; fixed-density 32²/64²/128² results show a diminishing sampled-maximum change. This remains an adaptation, not a reproduction: stages hit their update cap, KKT and refined reoptimization remain open, and the region/material details require justification. See [the L-shaped heat adaptation report](benchmarks/l-shaped-heat-adaptation.md), [the continuation report](benchmarks/heat-l-shaped-ks-continuation.md), and [the independent Q1 reference](benchmarks/heat-l-shaped-ks-reference.md).

Use finite support and sink patches where the repository defines its own benchmark. Treat each literature setup as a reproduction only when its parameters and numerical conventions are matched; label adaptations and internal variants explicitly. An 80×80 2D uniform-source case now supports a finite centered isothermal sink. This is an inspired Dirker–Meyer adaptation, not a reproduction; localized additive box hot spots now have case support in 2D and 3D; finite sink-region boundary support and source-profile shapes beyond axis-aligned boxes remain future work. The named-region mean-temperature response is available as an objective and, for single-load thermal-compliance cases, as an upper-bound constraint in both dimensions. A quadrature-sampled conservative KS maximum-temperature upper bound is now implemented for heat MMA/NAND in 2D/3D, with CPU/CUDA derivative and integration checks; the bound applies to sampled quadrature points, and an active L-shaped cap remains unqualified. Broader response constraints and multi-load aggregation remain future work. For thermal case definitions, start with [Gersborg-Hansen et al.](https://orbit.dtu.dk/en/publications/topology-optimization-of-heat-conduction-problems-using-the-finit/), the [2013 Dirker–Meyer square heat-sink paper](https://doi.org/10.1115/1.4024615) and its [public 2010 conference predecessor](https://www.researchgate.net/publication/304571322_Topology_optimization_for_an_internal_heat_conducting_cooling_scheme_in_a_square_domain), and [the published 3D volume-to-surface problem](https://doi.org/10.1016/j.ijheatmasstransfer.2013.08.015). For 3D elasticity, start with [Ferrari and Sigmund's implementation](https://orbit.dtu.dk/en/publications/a-new-generation-99-line-matlab-code-for-compliance-topology-opti/) and the [3D bridge-slab benchmark by Zegard and Paulino](https://paulino.scholar.princeton.edu/sites/g/files/toruqf6546/files/documents/SMO_16_BridgingTopologyOptimization_0.pdf).

1. Freeze the benchmark definitions and run manifests. Verify PDE and gradient tests separately from optimization and realization. Include matched NAND/SAND, CPU/GPU, solver, and conformal/implicit comparisons within measured capabilities. Compare compatible optimizer families—OC, MMA/GCMMA, BESO/ESO, trust-region, SQP, interior-point, and later registered methods—on appropriate matched problems. Hold geometry, filter radius, target volume, and stopping criteria fixed where their update rules permit; report each method's constraint errors, grayness or binary fraction, convergence, runtime, and realized-solid performance. Publish a capability matrix rather than implying every optimizer supports every formulation, response, or constraint type.
2. Archive the raw run data, code and dependency revisions, tolerances, commands, resource usage, geometry validation, and reanalysis results. Report failed runs and measured support limits. Write the research report with problem definitions, architecture, verification, results, performance, limitations, and reproducibility instructions.
3. From a clean checkout, reproduce the MVP, a large CPU run with default settings and one with a high-cost compatible stack, representative cases for each physics and formulation, an implicit case, a realized solid, and a report figure. Package the runner, schema examples, capability matrix, realization/validation tools, and report sources and outputs.

**Exit gate.** All 16 base cases have runnable inputs and checked references or stated tolerances. A reader can install the release, rerun the density-to-solid workflow, and trace each published numerical and performance result to a saved run.

## Release scope and technical contracts

### Target feature set

| Choice | First implementation | Full release target |
| --- | --- | --- |
| Physics | 2D small-strain isotropic elasticity using plane strain on the cantilever MVP | 2D plane stress and plane strain, 3D elasticity, 2D and 3D steady conduction, multiple load or source cases |
| Problem definition | One generated benchmark with a fixed load and volume target | Reusable case components and starter templates for meshes, boundary conditions, materials, load/source cases, objectives, constraints, and outputs; clear preflight diagnostics and self-contained resolved cases |
| Formulation | NAND with a reduced gradient; narrow Serial 2D Q1 heat and plane-strain elasticity SAND_SQP pilots, with an independent deal.II/NAND response check on the 8×4 elasticity case | NAND and SAND using the same residuals, responses, material law, and design mapping |
| Design | Cellwise densities, selectable SIMP penalization, identity/one-field/two-field/three-field mappings, one volume bound | Independently selectable/stackable 0–1 controls (SIMP, RAMP, smooth projection, robust projections, and optional grayness regularization); passive regions, continuation, and a separate evolving level-set workflow |
| FE discretization | Q1 is the default. Q2 supports assembled heat and elasticity in 2D and 3D; generic FEValues `matrix_free` Q2 supports heat and cantilever elasticity in 2D and 3D. Half-MBB and native deal.II `matrix_free_cpu` remain Q1/assembled respectively. | Case-selectable polynomial degree across elasticity and heat in 2D/3D, uniform/local h-, p-, or hp-refinement policies, verified field transfer, and convergence evidence |
| Responses and constraints | Compliance/thermal-compliance objective with a volume bound; heat also supports a named-region mean-temperature objective or MMA upper-bound constraint; 2D assembled Q1 cantilever MMA supports a sampled KS maximum von Mises inequality (small-mesh NAND adjoint gradient check passed; broader coverage open) | Response catalog selectable as objective, inequality constraint, or reported metric; includes max von Mises/selected principal stress, point displacement magnitude/directional projection, volume, and volume fraction, with independent case selection, units, bounds, scaling, and derivative support |
| Optimizer | OC for one volume inequality; MMA/GCMMA for declared smooth NAND cases; narrow Serial 2D Q1 SAND_SQP heat/elasticity pilots; a bounded 2D NAND elasticity ESO smoke path; experimental classic and connected BESO variants for binary single-load 2D elasticity cantilevers with one volume bound. The density-weighted classic BESO field presents a coherent truss-like load path; thresholded results still have measurable small components, so connectivity and member-width qualification remains open. The connected variant passes CPU/CUDA update tests and matched 64×32 and 512×256 fixed-budget connectivity, volume, attachment, and residual checks; convergence and broader problem coverage remain unqualified. Wider filtering trades lower perimeter for higher compliance. See `benchmarks/beso-small-quality-screen.md` and `benchmarks/beso-large-screen-512x256.md` | A selectable, extensible set spanning OC; separately selectable MMA and GCMMA; BESO and ESO; and classical trust-region, SQP, and interior-point methods (including IPOPT adapters). Keep the interface open to additional mathematical programming and topology optimization methods. Register each only with an explicit capability contract for constraints, derivatives, bounds, and NAND/SAND support |
| Linear algebra | Assembled CPU operator, direct reference solve, then preconditioned CG | Swappable direct and iterative solvers; select preconditioning independently of assembled or matrix-free operator application. Cover none, Jacobi, and assembled SSOR; a first geometric-MG option is now supported for generated 2D Q1 matrix-free heat, with wider mesh/response qualification still open. Evaluate scalable AMG for scalar systems outside that contract and block/Schur choices for SAND systems. Report compatibility, setup/apply cost, memory, iterations, and true residuals; preserve direct references and explicit support for SPD state systems and the SAND optimizer's systems |
| Geometry | Generated cantilever, realized watertight solid, and solid-only reanalysis | Generated and imported conformal meshes, analytic and sampled implicit geometry, and independently verified sharp-interface reanalysis |
| Material regions | One base material per optimization case | Named fixed material assignments across design and nondesign regions, with region-specific properties carried through state solves, gradients, export, and reanalysis |
| Execution | Reproducible CPU build with Kokkos design kernels | CPU baseline, device-resident conformal NAND path for both physics, and a documented capability matrix |
| Evidence | One reproducible density-to-solid run with numerical and geometry checks | At least 16 runnable optimization cases, separate PDE and derivative checks, and a reproducible final report |

### Design-field and filtering contract

Treat the design-field formulation and the filter implementation as explicit case options, and record both in resolved settings and result metadata:

| Field formulation | Fields and mapping | Gradient path |
| --- | --- | --- |
| One-field sensitivity filtering | The design density is physical density. Smooth the objective sensitivity before the optimizer update | Check the raw objective derivative and volume gradient by finite differences, and check the smoothed update direction against the filter rule |
| Identity mapping (`design_filter: "identity"`, `filter_radius: 0`) | The design density is physical density | Pass the raw objective and constraint gradients through unchanged; the filter and its transpose are exact copies |
| Two-field density filtering | Design density `x` maps through a density filter to physical density `rho = H x` | Differentiate through the filter with its transpose, `H^T` |
| Three-field projected density | Design density maps to filtered density `rho_tilde = H x`, then to projected physical density `rho = P(rho_tilde)` | Apply the projection derivative `P'`, then the filter transpose `H^T` |

The PDE response and volume constraint must each name their physical-density field. Give each field a distinct name and document its role. For robust projection, make the eroded, intermediate, and dilated fields selectable in final output. Allocate or transfer fields only when the active computation or requested output needs them. Check directional derivatives through the full mapping, including the volume constraint. For one-field sensitivity filtering, verify the heuristic update direction separately from the exact derivative. The case schema and optimization loops support selectable identity, one-field sensitivity, two-field density filtering, and three-field projected density; two-field remains the default. Identity mapping sets filter radius to zero and passes design and transpose gradients through unchanged. Single projection uses one smooth-Heaviside field for PDE and volume. Robust projection uses eroded density for the PDE, dilated density for the volume constraint and its move-limited correction, and intermediate density for reported fields; objective and constraint gradients use their corresponding projection derivatives followed by `H^T`. Serial/CUDA tests cover identity-copy behavior and the projection functions, continuation schedule, separate objective/volume filter-projection derivatives, and 2D/3D elasticity and heat optimization paths.

### Domain and material region contract

Most optimization cases still assign one material to the whole design. Generated 2D NAND heat and cantilever elasticity now accept case-level design and nondesign roles. The heat state APIs accept cellwise conductivity, and elasticity applies cellwise moduli derived from one global material and the density field. Use these coefficient paths as the role/material contract expands.

**Verified generated role-map slices:** named, axis-aligned `domain_regions` aligned to mesh cell faces support generated NAND heat volume-to-sink in 2D and 3D, and cantilever-compliance elasticity in 2D and 3D. Unassigned cells remain designable; overlapping selections and unsupported contexts are rejected during case validation. `nondesign_solid` cells remain at density 1, and `nondesign_void` cells remain at the configured minimum density and participate in the PDE at that numerical floor. Only design cells receive variables and count toward design-domain volume. Density-filter inputs include fixed values, passive physical sensitivities are masked before the filter transpose, and OC/MMA targets account for the fixed-cell affine contribution. The runner archives compact y-major 2D and z/y/x 3D role maps. The 8×4 filtered 2D heat case completed 20 updates and reduced thermal compliance from 7.45410 to 3.91109. The 8×4 Q1 elasticity case completed two OC updates and reduced compliance from 112.02702517620109 to 83.275299796777873; CPU/CUDA final compliance differs by 7.1e-14. The 6×4×3 heat case completed three updates with 59 design cells, 12 fixed-solid cells, and 1 keep-out cell; design-only volume is 0.4 and CPU/CUDA objective histories agree within 2.7e-15. The 6×4×3 elasticity case has 420 displacement DoFs, 59 design cells, 12 fixed-solid cells, and one keep-out cell; its compliance falls from 0.563423 to 0.509128 with volume 0.4 and CPU/CUDA histories agree within 1.1e-14. Regional OC/MMA/GCMMA 2D heat and elasticity checks and the 3D heat and elasticity OC cases pass on both backends. These are integration checks, not convergence or topology-quality evidence. The 3D heat slice requires two-field density filtering and rejects projection, regularization, one-field sensitivity mapping, response constraints, and BESO. The 3D elasticity slice requires OC/MMA, one load case, and two-field density filtering, and rejects projection, regularization, one-field sensitivity mapping, passive clamp/load cells, and BESO. The 2D elasticity slice supports robust projection with OC or MMA and requires a single load case. Regularization, one-field sensitivity mapping, BESO, checkpoints and multiple load cases remain unsupported. General unstructured imported physical groups, multiple material IDs, and passive-role transfer through refinement and realization remain open; the first regular 2D Gmsh heat role map is described in the [imported heat report](benchmarks/gmsh-heat-optimization-domain-regions.md). The density-weighted BESO filter remains unchanged. See the [2D heat](benchmarks/domain-regions-2d.md), [2D elasticity](benchmarks/domain-regions-elasticity-2d.md), [3D heat](benchmarks/domain-regions-heat-3d.md), and [3D elasticity](benchmarks/domain-regions-elasticity-3d.md) reports and the [3D elasticity case](cases/elasticity-domain-regions-3d.json).

- Let each generated rectangle or box and each imported physical cell group define a named region. Resolve every cell to one optimization role and, for material-bearing cells, one material ID. Support design cells, nondesign solid cells with fixed material, and nondesign void cells for keep-outs. Keep role and material assignments independent so the same material can be used in either a design region or a fixed solid. Preserve existing cases by treating cases without regions as a fully designable domain with one base material.
- Document coordinates, units, cell selection on interfaces, defaults for unassigned cells, and rules for overlaps. Reject conflicting role assignments, ambiguous material assignments, empty selections, missing material references, and out-of-domain or dimension-incompatible definitions at preflight. Keep volume region tags distinct from boundary and response tags so a support, load, source, sink, or measurement can refer to the intended geometry.
- Define a named material table with elastic Young's modulus and Poisson ratio and thermal conductivity as applicable. Validate physical ranges and units. In design regions, apply SIMP or RAMP to the assigned material and its specified positive floor. Use fixed constitutive properties in nondesign solids. Define whether a keep-out participates in the density PDE through a numerical floor or is excluded from the analysis mesh, and test boundary conditions for the chosen treatment. Material IDs are prescribed inputs to this stage.
- Allocate design variables and gradients only on design cells. Specify filter neighborhoods and normalization at role and material interfaces, including any fixed-cell contribution. Preserve passive values through filtering, projection, robust field variants, continuation, and optimizer updates. Apply the matching transpose on the active design variables and verify objective and volume derivatives at interfaces.
- Default the regional-case volume fraction to design material divided by design-domain volume. Report design, fixed-solid, keep-out, and total material volumes separately, and state the denominator and treatment of fixed solids for any total-domain budget. Reject infeasible budgets before solving. Use mesh cell measures or cut-cell measures as appropriate.
- Save the resolved region map, material IDs, role masks, and material and volume conventions with run artifacts. Preserve fixed solids and keep-outs during thresholding, attachment preservation, and remeshing. Keep the material map with the realized geometry so reanalysis can recover heterogeneous properties. Test that refinement and mesh transfer preserve roles, interfaces, and region measures within stated tolerances.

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
| Continuation and regularization options | Selectable schedules for SIMP penalty, RAMP parameter, projection sharpness, and regularization strengths | Linear schedules implemented for SIMP, RAMP, projection beta and regularization weights; a bounded comparison is complete. Larger converged comparisons remain open |

Material interpolation changes PDE coefficients. Projection changes the physical-density field. Regularization adds an objective term with its own derivative. Keep these choices independently configurable wherever the field mapping supports the combination. Hard thresholding converts a final field into geometry at realization time. Stage 2 scales the implemented choices, Stage 4 adds regularization schedules, and Stage 8 compares the resulting designs.

The run summary reports final grayness as the fraction of physical-density cells strictly between 0.1 and 0.9. History CSV files record objective, volume, change, active material law and parameter, and grayness at every iteration, including each continuation stage. Compare methods at matched mesh, filter radius, target volume, and stopping tolerances. Report grayness and optimized volume together with the realized part's area or volume.

### Dimensional support contract

Dimension is selected explicitly in every resolved case (`2` or `3`). Generated 2D meshes use rectangles; generated 3D meshes use boxes with an explicit depth and subdivision count. Imported and implicit geometry must likewise declare its dimension and provide dimension-compatible boundary and region tags. Models and components advertise supported dimensions, and configuration validation must reject unsupported combinations before a solve begins. Do not silently flatten 3D inputs or interpret a 3D mesh as a 2D problem.

The 2D MVP comes first. The scale and realization gates then cover both dimensions, and 3D remains a release requirement. The full release must support both elasticity and heat optimization in 2D and 3D. For each dimension, verify fixed-design state solves, sensitivities, optimization, and output fields. Run the portable optimization/design kernels on CPU and CUDA where available; tests must cover both backends and record any finite-element operations that still execute on the host.

Let `x` be the design variables, `rho(x)` the physical density after filtering and optional projection, and `y_i` a displacement or temperature field for load case `i`. Use the discrete free-DOF residual `R_i(y_i, x) = A_i(rho(x)) y_i - b_i(x)`, with prescribed field values incorporated consistently. Linear elasticity uses the symmetric gradient and an isotropic constitutive law. Heat conduction uses the temperature gradient and scalar conductivity. Use positive stiffness and conductivity floors for the density models. Keep design-dependent right-hand-side terms in the derivative contract so extensions can account for them.

For a constraint `g(x, y_i)` scoped to case `i`, NAND uses that case’s adjoint and SAND supplies zero partials for every other state block. Both formulations use the same named constraint assignments and shared design variables.

- **NAND (nested analysis and design).** The optimizer proposes `x`. Solve each state equation, evaluate the responses and constraints, then obtain reduced gradients from adjoints and the transpose of the design mapping. For a response `J`, solve `R_y^T lambda = J_y^T` and evaluate `dJ/dx = J_x - lambda^T R_x`. For compliance with homogeneous essential data and a fixed load, reuse the state as the adjoint when the operator is symmetric.
- **SAND (simultaneous analysis and design).** The optimizer owns `(x, y_1, ..., y_n)` and enforces `R_i = 0` as equality constraints. Supply objective and constraint partial derivatives, residual Jacobian and transpose actions, and the sparse representation required by the first optimizer adapter. Establish variable and residual scaling, supported Hessian treatment, and feasible-state initialization. Terminate on physical residuals, design constraint violation, and stationarity using thresholds defined per experiment.
- **Compare the two on equivalent discrete problems.** Use shared meshes, loads, filters, initial design, and continuation stages. Evaluate both final designs with an independent state solve. Report objective, volume and other constraint errors, state residual, stationarity, time, and peak memory. Topology optimization is nonconvex, so retain feasible outcomes with different objectives and explain the comparison conditions.

### Proposed repository layout and boundaries

| Location | Owns |
| --- | --- |
| `Models/` | Elastic and thermal PDEs, material interpolation, state residuals, and derivative actions |
| `Responses/` | Objectives and constraints with state and design partial derivatives |
| `Solvers/` | Operator and preconditioner adapters, state and adjoint solves, solver diagnostics |
| `Optimizers/` | Optimizer adapters and capability checks for gradient requirements, density/update representation, bounds, inequalities, equalities, and NAND/SAND compatibility; register additional methods without embedding them in physics models |
| `Design/` | Design fields, filters, projections, passive masks, and level-set updates |
| `Meshes/` | Mesh generation and import, boundary and region tags, implicit geometry and quadrature |
| Realization tools | Field-to-solid conversion, geometry validation, export, and reanalysis inputs |
| `App/` | Case schema, component construction, NAND and SAND drivers, CLI, and run output |
| `benchmarks/`, `tests/`, `report/` | Cases and reference manifests, numerical checks, and reproducible report sources |

Create directories as their first features land. Keep deal.II types in discretization and operator code, Kokkos views in kernel and data adapters, and third-party optimizer types in their adapters. Use a run configuration to select components. Require each component to declare the capabilities it needs and provides, including equality support, matrix symmetry, assembled matrix access, vector memory space, and mesh support. Validate the requested combination before assembling a system. A new response, optimizer, or solver should require an adapter and registration plus its numerical checks.
