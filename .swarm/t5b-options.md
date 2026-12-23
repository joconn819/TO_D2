# Stage 5 portable bracket option gates — bounded option-matrix plan

Slug: `t5b-options`. Date: 2026-12-23. Direction: inspect the 2D Gmsh bracket
and 3D bracket validation/option gates (`tools/case_config.py`,
`Models/Elasticity.cc`, `Models/Heat.cc`, the Gmsh and 3D bracket models) and
`tests/check_production_portable_switches.py`; identify which small option-matrix
additions can be safely unlocked or tested now without broad architecture
changes, and which should remain rejected/documented. No production edits.

## Reading of the gates (exact text)

`tools/case_config.py` Gmsh 2D L-bracket gate (`gmsh_l_bracket`, ~2940–3005) is
one monolithic `and`-chain: dimension 2, NAND, MMA, Q1, plane stress|strain,
`operator_representation in {assembled, matrix_free, matrix_free_portable}`,
CG/CGJacobi for non-assembled, `design_filter == two_field_density`,
`filter_storage == csr`, `material_interpolation == SIMP`,
`penalty_final == penalty`, `penalty_continuation_iterations == 0`,
`regularization_type == none`, response compliance or bracket stress objective,
at most one supported stress constraint, no `load.cases`, and
`mesh.refinement_level == 0`. Everything else raises the single message.

3D bracket pilot gate (`_validate_l_bracket_stress_3d_pilot`, 1327–1458) is a
strict field-whitelist (`allowed` sets); `linear_solver` must be
`SparseDirectUMFPACK` (assembled) or `CGJacobi` (matrix_free); fixed unit
modulus/ν=0.25/−1 resultant/fixed SIMP/two_field_density; `solid_refinement_level`
0 or 1 with the 60×60×6 cap; one stress constraint or stress objective.

## Empirical validation probes (current Serial binary, `/tmp/t5bopt/`)

2D Gmsh bracket (`l-bracket-20x20-portable-ks-stress`):
- Rejected by `case_config.load_case`: `filter_storage=on_the_fly`,
  `material_interpolation=RAMP`, `design_filter=three_field_projected` (and hence
  every projection mode), `design_filter=identity`, `design_filter=one_field_sensitivity`,
  `regularization_type in {gradient, phase_field, double_well}`,
  `penalty_final != penalty` with `penalty_continuation_iterations > 0`.
- Accepted by validation (proved): `linear_solver=CG` (ran 2 updates on Serial,
  residual 6.42e−11), `operator_representation=matrix_free_portable` (same
  model path as `matrix_free`), plane stress/strain, realization, principal
  stress objective/constraint, conservative aggregation, `feasible_line_search`,
  volume bounds.
- So the 2D bracket rejection is validation-only for the rejection cases
  (`case_config.load_case` raises before any model call; the model has no flags
  to reach it), but the
  underlying `Models/ElasticityGmshOptimization.cc` `optimize_gmsh_l_bracket`
  is hard-wired: `material_stiffness(..., MaterialInterpolation::simp)`,
  `DensityFilterFromPoints` with no projection/regularization, no
  `regularization`/`projection` members in `ElasticityGmshOptimizationProblem`.
  Unlocking RAMP/projection/regularization means new model plumbing
  (material parameter continuation, projection kernel, host filter), not a
  validation edit.

3D bracket pilot (`l-bracket-3d-portable-ks-stress`): rejects `linear_solver=CG`,
`operator_representation=matrix_free_portable` (spelling), RAMP, identity filter,
`filter_storage=on_the_fly` and regularization with "unsupported ... settings";
`n=40` with `nz=2`, volume bound, and stress-constraint variant validate.
Accepts all existing 20/40/60 × nz 1–6 grids.

Heat:
- 2D gmsh `heat-l-shaped-portable-32x32`: accepts `filter_storage=on_the_fly`,
  `material_interpolation=RAMP` with continuation, `penalty` continuation,
  `optimizer=MMA`; rejects projection on the regional Gmsh heat path
  ("regional smooth projection requires generated 2D elasticity"), gradient
  regularization ("domain_regions currently require regularization_type=none"),
  and a single `mean_temperature` constraint ("response constraints currently
  require heat MMA/NAND ...", heat allows one response inequality only, so the
  gmsh portable heat path is compliance-only by validation).
- 3D generated heat portable has its own 3D response guards (mean/KS objective
  accepted by model per bracket-responses); not re-probed.

Existing `tests/check_production_portable_switches.py` is a generated-cantilever
+ generated-box heat 12-stack screen (`default`, `ramp_mma`, `robust_phase_mma`),
3 updates, assembled direct vs `matrix_free_portable` on 8×4 / 6×3×3 boxes. It
takes ~7 s on Serial and currently passes (12/12, max objective gap 5.12e−11,
max density gap 2.98e−8) — verified by running it against
`build/repo-serial/projection-bin/topd2`. It does **not** touch any bracket and
its stacks are not a portable-bracket option matrix.

## Prioritized bounded plan (all small, no architecture work)

### P1 — Lock the tested-now option matrix in a portable bracket test (well bounded)
Add `tests/check_bracket_portable_options.py` (or a `--bracket` mode in the
existing screen) that runs, per backend, a short 2–3 update parity of the
**already-valid** bracket options that are untested in the archive:
- 2D Gmsh bracket: `CG` vs `CGJacobi`, `matrix_free_portable` vs `matrix_free`,
  principal-stress objective and `feasible_line_search` already validated but
  only bracketed in existing tools. **Do not add plane-strain stress**: the
  stress constraint gate requires plane stress (see dead-end below), so only
  compliance-objective plane strain is admissible and needs no new matrix row.
- 3D bracket pilot: `backend=cuda` with `CGJacobi` portable, `n=20,nz=1` (one
  depth cell), `n=40,nz=1` small, conservative aggregation, principal objective.
Expected files: new `tests/check_bracket_portable_options.py`; optional
`cases/l-bracket-20x20-portable-cg.json` and `cases/l-bracket-3d-portable-small.json`;
record in `benchmarks/portable-gmsh-elasticity.md` + `portable-bracket-3d.md`.
Commands: run with Serial and CUDA builds (`--backend serial|cuda`), if a
`gmsh-elasticity-optimize` parity check is needed, use the compiled CLI directly
as `tools/topd2.py` does. Acceptance: 2-update Serial/CUDA agreement ≤2e−5
objective and density (existing platform tolerance), and assembled-vs-portable
≤2e−5; no validation gate edits; payload archived under
`docs/assets/data/portable-bracket-options-<date>/` and a task entry in PLAN.
Risk: low (only tests/benchmarks/docs; no product gates). This closes the
"missing production coverage" for bracket dimensions/solvers that bracket
direction found untested.

### P2 — Isolate the 2D bracket option gate seam for RAMP/projection/regularization (small, not yet)
Refactor the 2D bracket `and`-chain in `tools/case_config.py` (~2961–2993) into
named predicates (solver/kinematics/response/mapping/filter/extras) with no
behaviour change, and add `tests/test_case_config_bracket_gates.py` that pins
each currently rejected field with the specific message. This is the necessary
pre-step for any later option unlock; it is pure validation (≈20 lines) and can
land now even though the model still lacks the options.
Expected files: `tools/case_config.py` (only refactor), new
`tests/test_case_config_bracket_gates.py`.
Commands: `python3 -m unittest tests.test_case_config_bracket_gates`;
`python3 tools/topd2.py validate cases/l-bracket-20x20-portable-ks-stress.json`.
Acceptance: identical resolved JSON for all existing cases; every currently
rejected option still raises `CaseConfigError` with the existing text; suite
count increases by the new cases. Risk: low; do only if P1 is not the priority
(the codebase prefers behaviour tests over pure refactors).

### P3 — Extend the production-switch screen to brackets, one stack at a time (medium)
Only after the model seam exists: add `l-bracket-20x20` to
`check_production_portable_switches.py` as a separate `bracket` table reusing
the existing `field()`/history comparison, first with `default` (SIMP CSR),
then `CG` and `matrix_free_portable`; this requires the CLI runner
`_run_gmsh_l_bracket_case` to accept the new options and `ElasticityGmshOptimizationProblem`
fields. **Not now** — the model has no RAMP/projection/regularization/on-the-fly
wiring; adding them is a separate model task (material parameter continuation,
projection kernel in `optimize_gmsh_l_bracket`, filter storage selection), not
a bounded option-matrix addition. Document as blocked, not scheduled.

### Remain rejected/documented (do not unlock now)
- 2D Gmsh bracket: RAMP material interpolation, `one_field_sensitivity` /
  `identity` / `three_field_projected` mapping, `robust_three_field`, any
  projection, gradient/double-well/phase-field regularization,
  `filter_storage=on_the_fly`, penalty continuation, `domain_regions`, load
  cases, refinement, second stress constraint, displacement constraints. The
  cause is the model, not just validation: `optimize_gmsh_l_bracket` hard-codes
  SIMP (no RAMP continuation), builds one CSR `DensityFilterFromPoints` with no
  projection/regularization, and `ElasticityGmshOptimizationProblem` has no
  such fields. Unlocking validation alone would be silently wrong (parameters
  ignored).
- 3D bracket pilot: `matrix_free_portable` spelling (only `matrix_free` is
  accepted; config/CLI names diverge — document, don't rename), `CG` solver on
  the 3D pilot (model only supports CG-Jacobi: `LBracketStress3D.cc` hard-codes
  `portable->solve(..., true)` Jacobi),
  RAMP / identity / on-the-fly / projection / regularization ("unsupported
  ... settings"), grids outside 20/40/60 × nz 1–6, non-unit material/load.
  Principal-constraint uniform-start failure is a feasibility property, not a
  gate.
- Heat: projection/regularization on regional 2D Gmsh heat, more than one
  response inequality (model limit, not portable), mean/KS objective on Gmsh
  heat (currently compliance-only). Do not touch in this task.

## Evidence / dead ends
- I could not run a no-validation binary path to test whether the Gmsh model
  happens to accept RAMP/projection: the compiled CLI (`--gmsh-elasticity-optimize`)
  has no flags for them and `ElasticityGmshOptimizationProblem` cannot express
  them; probing via `tools/topd2.py` stops at validation, and I did not
  compile a validation-bypass probe. So "model already supports material interpolation"
  from the bracket direction is only true for the generated `Models/Elasticity.cc`
  cantilever, **not** for `optimize_gmsh_l_bracket` (hard-coded SIMP).
- `matrix_free_portable` on 3D pilot rejected by whitelist (proved above);
  only `matrix_free` is accepted. `CG` on 3D pilot also rejected.
- `check_production_portable_switches.py` passes on current Serial build
  (12/12; 6.9 s), and `check_portable_elasticity_cases.py` /
  `check_portable_heat_responses.py` pass; none includes a bracket.
- 2D Gmsh bracket with `discretization.kinematics=plane_strain` on
  `l-bracket-20x20-portable-ks-stress`: **rejected** by the response-constraint
  gate (`ks_stress_requested` with `benchmark=l_bracket` requires
  `plane_stress` at ~2656–2669 and principal-only at 2603–2609; an explicit
  `ks_maximum_von_mises_stress` constraint requires plane-stress Gmsh
  L-bracket). So the accepted kinematics is only useful for compliance
  objective (proved: compliance-only `plane_strain` runs 2 updates), not the
  stress constraint; keep plane-stress as the documented bracket configuration.
  (Proved: `topd2.py run` fails before solve for the stress case.)
- 2D Gmsh bracket stress line search / principal objective / feasible start
  already work on Serial 2-update (`/tmp/t5bopt/cg`, residual 6.42e−11).

## Open gaps
- Real CUDA probe of new P1 options (build exists; not run here to avoid
  claiming parity without evidence).
- Whether plane-strain 2D bracket stress is meaningful for the von Mises
  plane-stress sampler (only kinematic forwarding checked at validation).
- 3D bracket operator reuse (T5.B-reuse) is the other bounded code task; P1
  should not duplicate it.
