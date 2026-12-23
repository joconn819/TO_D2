# Stage 5 production portable operators: bracket stress and heat response gaps

Slug: `bracket-responses`. Date: 2026-12-23. Direction: identify remaining Stage 5
integration gaps for production portable operators in stress brackets and heat
responses (generated/imported 2D/3D bracket stress, temperature/mean-temperature/KS
responses, multiple constraints, realization interactions, tests). No source edits.

## Method

- Read `PLAN.md` (all checkpoints, Stage 5 requirements), `benchmarks/portable-gmsh-elasticity.md`,
  `portable-bracket-3d.md`, `portable-heat-q1.md`, `production-portable-switches.md`,
  `portable-production-profile.md`, `production-portable-{elasticity,heat}-scale.md`,
  `portable-scale-results.md`.
- Read validation in `tools/case_config.py` (`matrix_free_portable` gate at ~2209–2232,
  response/constraint rules ~2415–2900, Gmsh L-bracket ~2967–3004, 3D stress pilot
  `_validate_l_bracket_stress_3d_pilot` ~1322–1490), model guards in `Models/Elasticity.cc`
  (~1934–1955), `Models/Heat.cc` (~1060–1075), `Models/Heat3D.cc`, `Models/LBracketStress3D.cc`,
  `Models/PortableHeatQ1.{hpp,cc}`, `Models/PortableElasticityGmsh.{hpp,cc}`, `App/main.cc`
  (`run_l_bracket_stress_3d_pilot` ~3777–3995), portable audit tools and tests.
- Empirical validation probe (`/tmp/probe.py`, `/tmp/probe2.py`) with `load_case()` over ~35
  portable bracket/heat variants, followed by real 2-update case-runner probes on both
  existing builds (`build/repo-serial/projection-bin/topd2`,
  `build/repo-cuda/projection-bin/topd2`) into `/tmp/bswarm` with the 4 case files from the
  reports. No repository or `results/` changes.

## What is already qualified by the cited reports (do not redo)

- 2D imported Gmsh L-bracket (plane stress), `matrix_free` CG/CGJacobi: compliance + one
  volume-normalized KS von Mises stress constraint, MMA, two_field_density, `filter_storage=csr`,
  fixed SIMP, no regularization/regions/refinement/load cases. Serial/CUDA 2-update parity
  (density 2.84e−13). `cases/l-bracket-20x20-portable-ks-stress.json`.
- 3D true-notch L-bracket pilot (`benchmark=l_bracket_stress_3d_pilot`, fixed 1×1×0.2 box,
  n∈{20,40,60}, nz 1–6), `matrix_free` CGJacobi: compliance + one KS von Mises/principal
  constraint (or KS stress objective), MMA, fixed modulus/nu/patch/results.
  `cases/l-bracket-3d-portable-ks-stress.json`. Note: config uses
  `operator_representation="matrix_free"`; `"matrix_free_portable"` is a separate config
  spelling rejected by 3D pilot validation (see below).
- Portable Q1 heat: 2D imported L-shaped (gmsh) and 3D generated box, `matrix_free_portable`
  CG/CGJacobi, homogeneous Dirichlet, compliance objective; host unit test covers KS/mean
  temperature responses without an end-to-end case run; the end-to-end response check
  (`tests/check_portable_heat_responses.py`) covers one mean-temperature *constraint* on a
  generated 8×4 2D and 4×3×2 3D case; 3D generation with projection accepted; source
  citation in the report shows a cross-config repetition.
- Generated 2D/3D cantilever portable elasticity (compliance, 12-stack switch screen) and
  512×256 / 64×32×32 default-scale 20-update parity.
- Transfer profile: compliance-only heat keeps state resident; stress/temperature responses
  and 3D bracket still rebuild setup per evaluation and copy states to host.

## Measured current behavior (my probe, both builds, 2 updates)

Passing end-to-end now (case runner, Serial and CUDA, matching within 1e−6):
- 2D Gmsh bracket: `l-bracket-20x20-portable-ks-stress` (default), conservative and
  volume-normalized KS aggregation, CG (not only CGJacobi), KS principal objective/constraint
  (`ks_maximum_principal_stress` objective, `ks_minimum_principal_stress` constraint/objective),
  realization enabled.
- 3D bracket pilot: default, conservative aggregation, CG, max/min principal objective,
  `backend=cuda`, 2-field density 20-update cap accepted.
- Heat `matrix_free_portable`: 2D L-shape and 3D 8×6×4 compliance with CG and CGJacobi;
  3D generated mean-temperature objective and KD/KS temperature constraint (`h3-mean-obj`,
  `h3-ks-obj`, `h3-ks-constr`, `h3-mean-constr` all complete and Serial/CUDA agree within
  1e−12); 3D generated three_field_projected stack.

Hard validation rejections for portable cases (the gate text, not inferred):
- 2D bracket: only `two_field_density` + `filter_storage=csr` + fixed SIMP + no
  regularization + no regions + no `mesh.refinement_level` + single load. Identity filter,
  gradient/phase-field regularization, RAMP, on-the-fly filter, projection, domain_regions,
  refinement level 1, `load.cases`, a second stress constraint, and any displacement
  constraint (requires 2D cantilever) all raise `CaseConfigError`.
- 2D bracket stress objective is plane-stress-only; `ks_maximum_von_mises_stress` objective
  with portable fails; `ks_maximum_principal_stress` objective is accepted.
- 3D bracket pilot: fixed SIMP/Q1/unit modulus/1×1×0.2/20–60 grid; identity filter,
  gradient regularization, RAMP, two stress constraints, `matrix_free_portable` spelling,
  failure on `b3-min-principal-constr` at run time ("uniform 3D L-bracket start violates
  stress bound") — the 3D principal constraint cannot start from uniform density.
- Heat: 2 constraints rejected ("heat currently supports one response inequality alongside
  volume"); `ks_maximum_temperature` *objective* requires generated rectangle/box
  (gmsh formal L-shape target fails validation); `h2-mean-obj` on gmsh L-shape fails the
  model guard ("invalid mean-temperature optimization parameters") — gmsh heat accepts only
  thermal_compliance objective; projection on regional 2D heat gmsh rejected; 3D heat
  realization requires a full-face sink attachment (not configured in portable case).
- No portable-candidate case exists for generated 2D/3D *stress* (cantilever stress uses
  assembled-only `Models/Elasticity.cc` guard: `ks_stress_constraint` requires
  `operator_representation == assembled`).

## Ranked remaining gaps (with evidence and bounded fix size)

1. **3D stress bracket cannot reuse one portable operator across evaluations; setup is
   rebuilt per evaluation, and response/adjoint paths copy state to host.** Profile report:
   3D bracket 3 setup calls for 2 evaluations, 128,304 B D2H; 2D bracket reuses setup but
   still copies 28,512 B for 6 solves. `Models/LBracketStress3D.cc` constructs a new
   `PortableElasticityQ1<3>` per evaluation (line ~39–89) and copies the state back to host
   for stress sampling (line ~211/316). Closest to the Stage 5 5.B.2 requirement and a
   bounded, locally verifiable change (reuse setup/operator across evaluations, then move
   stress-adjoint RHS/contraction or energy to the execution space). Needs a fresh transfer
   profile to prove zero solve-region D2H, as was done for compliance-only heat.
2. **Multiple-response and response-constraint breadth on portable heat.** The portable heat
   path is documented only for compliance optimization; a rubber-stamp audit shows
   mean-temperature/KS objective and constraint are not implemented end-to-end for gmsh
   2D heat (only thermal_compliance allowed) and only one response inequality is allowed.
   The 3D generated KS/mean objective and constraint now run portable (my probe), but no
   archived test/script covers them. Bounded test+docs task: add a portable-operator case
   matrix for hvac 2D gmsh (`mean_temperature`, KS constraint) and confirm/land 3D mean/KS
   in `tests/check_portable_heat_responses.py`; widening validation is a separate follow-on
   that touches product constraints (one response inequality is a model limit, not just a
   portable one).
3. **Portable 2D bracket option matrix.** The Gmsh bracket gate is narrower than the
   portable operator (`Matrix-free` assembled and portable) supports: no RAMP, projection,
   regularization, identity filter, on-the-fly storage, regions, refinement, load cases,
   or displacement constraint. The 12-stack production switch script is cantilever-only
   (`tests/check_production_portable_switches.py`: 4 physics×dimension pairs, not
   `benchmark=l_bracket`). A bounded task is to extend validation + reference checks one
   stack at a time, starting with RAMP continuation (MMA) and projection on the 2D
   bracket, then re-run the two-update Serial/CUDA audit. (RAMP/regularization may need
   model wiring first: my probe shows only validation rejects; model supports material
   interpolation generally.)
4. **No production portable case/test for generated 2D/3D stress (cantilever).** The
   assembled-only guard in `Models/Elasticity.cc` (line 1934–1935) makes the generated
   cantilever portable path compliance-only, while `Responses/ElasticityStress.hpp` and the
   Gmsh/bracket pilots exist. Either document this as capability limit or add one generated
   2D plane-strain portable KS-stress integration test; 3D stress portable has the same
   guard and similar work.
5. **Cross-build/source determinism of portable stress brackets** remains only a small-case
   fact (2e−13 density parity for 2-update runs). The Stage 5 "scale and convergence
   qualification" has no 512×256 2D / 64×32×32 3D *stress* or *response* run; the only
   scale runs are compliance objectives. The $300$ s replay cap and prior stops remain;
   an eligible pilot would need the 4 GiB/6 GiB budgets.

Dead ends / rejected attempts:
- Filling the portable 2D bracket with `domain_regions` to open regional-stress coverage is
  rejected at validation on all gmsh bracket cases (`physical_group` needed; L-bracket gate
  rejects regions) — a separate regional Gmsh bracket path exists only in the assembled
  path (4.A.6/4.A.7).
- Trying `ks_minimum_principal_stress` lower bound `−100` on the 3D uniform start is
  infeasible by design; not a bug, but means the 3D principal-constraint pilot needs a
  nonuniform feasible start (no portable evidence exists).
- `matrix_free_portable` spelling on 3D pilot is rejected; only `matrix_free` is accepted
  there. Worth documenting rather than renaming: the config/CLI names diverge between 2D
  bracket and 3D pilot.

## Proposed next bounded task (smallest high-value)

**T5.B-reuse: reuse the 3D portable stress-bracket operator across evaluations and
eliminate solve-region host copies for stress responses, with transfer-profile proof.**
- Build both trees (serialized, 4 GiB). Extend `topd2.elasticity.setup` / `solve`
  profiling to the 3D bracket pilot (already `Kokkos::Profiling::ScopedRegion` in
  `Models/PortableElasticityGmsh.cc`); verify zero `solve` D2H bytes for the two-update
  `l-bracket-3d-portable-ks-stress` case, matching the compliance-only heat precedent.
- Expected scope: `Models/LBracketStress3D.cc` (cache the `PortableElasticityQ1<3>` per
  design-set, keep state/adjoint resident and expose a host contraction), one CTest
  in `tests/test_l_bracket_stress_3d.cc`, one new 2-update audit to prove parity within
  the existing gates and byte-identical history.
- Then (separate task) add a portable `mean_temperature`/KS response case matrix for 2D
  gmsh and 3D generated heat (`tests/check_portable_heat_responses.py`) and record the
  supported option matrix in `benchmarks/portable-heat-q1.md` + `production-portable-switches.md`.
- Do not touch the one-response-inequality heat limit or the cantilever stress guard until
  the reuse/profile change lands.

## Notes

- Files/probes: `/tmp/bswarm/` (case JSONs, per-run outputs, serial and CUDA), `/tmp/probe.py`,
  `/tmp/probe2.py`, `/tmp/mkcases.py`. No repository files modified.
- Open gaps not explored: MPI/device-resident response adjoints, gmsh 3D bracket (no
  conformal 3D gmsh bracket implementation exists), scale/convergence eligibility of
  portable stress-bracket meshes, and the exact provenance discrepancy in the portable
  heat report (the reproduce commands say `cases/heat-l-shaped-portable-32x32.json` with
  `--cells 768` while the case file says `iterations: 2` and the evidence directory may
  reflect the 32×32 mesh; verify against the archive before citing).
