# Swarm synthesis — Stage 5 follow-up (2026-12-23)

## Executive recommendation

**Land the bounded cleanup and option-matrix lock now; do not launch a large
scale job or claim response residency.** The 3D stress-bracket optimizer already
reuses one portable setup (`setup.calls == 1`); the stale "3 setups per
evaluation" claim in older reports should be corrected. The remaining solve
D2H is genuine host sampling, not a setup bug. The next incremental code step is
to use the portable device-side `state_work()` contraction for compliance, while
pin existing reuse and add bracket option tests; full device-side stress/adjoint
response residency remains a larger kernel task.

## Reports and findings

### `t5b-operator` (`.swarm/t5b-operator.md`)

- `LBracketStress3DOptimization.cc` constructs one `LBracketStress3DEvaluator`
  before the loop; `LBracketStress3D.cc` owns one `PortableElasticityQ1<3>`.
  Commit `098cccbe` already made setup reuse happen.
- The observed 6 solve D2H copies (128,304 B) are from
  `copy_solution=true` on state and adjoint at `LBracketStress3D.cc:211,316`.
- Naive `copy_solution=false` is invalid: host `FEValues` stress sampling,
  adjoint RHS assembly, and cross-energy read the host state. A true device
  response requires a larger kernel (device KS reduction, device RHS solve
  entry, cross-energy functor).
- Minimal safe cleanup: use `portable->state_work()` for portable compliance
  (precedent in `ElasticityGmshOptimization.cc`), keeping host sampling intact.
- Found a pre-existing CUDA CMake link omission for `test_elasticity_mbb`
  (missing `Models/PortableElasticityGmsh.cc`); fixed in this pass.

### `t5b-profile` (`.swarm/t5b-profile.md`)

- Measured 2-update `l-bracket-3d-portable-ks-stress` CUDA profile:
  `setup.calls == 1`, `setup.h2d_bytes == 478,336`; `solve.calls == 6`,
  `solve.d2h_bytes == 128,304`; `energy.d2h == 12,288`; `outside == 0`.
- Serial/CUDA 2-update parity is clean (density max diff ~1.2e−13).
- Acceptance: pin `setup.calls == 1`; target solve D2H reduction only with a
  real device response path, not by moving copies to another region.

### `t5b-tests` (`.swarm/t5b-tests.md`)

- Added `tests/test_portable_case_profile.py` (9 tests) covering resident
  acceptance, solve-D2H rejection with `--require-resident`, missing phases,
  bad counters, CLI exit codes, and archived profiles.
- Added `tests/test_portable_matrix_inventory.py` (6 tests) pinning current
  `c3_manifest_coverage.AXES`, 42-screen pairwise coverage, selection rows,
  flags, and archived screen consistency.
- Registered both CTests in `CMakeLists.txt`; direct unittest and focused
  CTest runs pass on both configured trees.

### `t5b-options` (`.swarm/t5b-options.md`)

- 2D Gmsh bracket validation is intentionally narrow; the model itself
  hard-codes SIMP, CSR filtering, no projection/regularization. Unlocking
  validation alone would silently ignore options.
- Already-valid but untested bracket paths: 2D `CG`, `matrix_free_portable`
  spelling, principal objective, `feasible_line_search`; 3D `backend=cuda`,
  `n=20,nz=1`, conservative aggregation.
- Recommended P1: add a small `check_bracket_portable_options.py` for those
  already-valid rows; P2 would refactor validation predicates later; do not
  unlock RAMP/projection/regularization until model plumbing exists.

### `t5b-reporting` (`.swarm/t5b-reporting.md`)

- Fixed broken results link
  `portable-gmsh-elasticity-20261220/cuda/operator-test.log` →
  `portable-gmsh-cuda-test.log`.
- Added `tools/audit_site_links.py` and `tests/test_audit_site_links.py`;
  site links pass.
- Refreshed `benchmarks/release-evidence-manifest.json` for intended prior
  report/bridge additions; `tools/audit_release_evidence.py` now exits 0.
- Added `/results/` to `.gitignore` (untracked 85 MiB outputs remain on disk
  but no longer dirty `git status`).
- Qualified three capability rows in `docs/results.html`: CUDA stress replay
  scope, Q2 matrix-free host FEValues, SAND heat-SQP cross-build stop.
- Recorded the 2D 512×256 and high-cost elasticity protocol-limited stops in
  `PLAN.md`, `benchmarks/portable-scale-protocol.md`, and
  `benchmarks/production-portable-elasticity-scale.md`.

## What is now implemented in the worktree

- `LBracketStress3D.cc`: portable compliance now uses `state_work()`.
- `CMakeLists.txt`: new profile/matrix tests registered; CUDA
  `test_elasticity_mbb` now links `PortableElasticityGmsh.cc`.
- New tests: `tests/test_portable_case_profile.py`,
  `tests/test_portable_matrix_inventory.py`, `tests/test_audit_site_links.py`.
- New tool: `tools/audit_site_links.py`.
- Reporting/gate fixes: manifest refresh, results link, `.gitignore`,
  capability qualifications, protocol-stop records.

## What remains / next bounded steps

1. Run/verify focused CTests and the release/site audits after all edits;
   commit and push docs changes per AGENTS.md.
2. Update `benchmarks/portable-production-profile.md` to state that 3D
   bracket production optimization already reuses one setup (`setup.calls ==
   1`), while the archived Dec 20 3-setup profile predates `098cccbe`.
3. Add the P1 bracket option parity test (`check_bracket_portable_options.py`)
   for already-valid solver/spelling/aggregation rows.
4. Schedule the full device-resident stress/adjoint response kernel as a
   separate bounded change; do not relax `--require-resident` or move D2H
   regions to game the checker.
5. Do not launch 2D elasticity 512×256 or high-cost elasticity scale pairs
   under the standing 3600 s protocol without an explicit budget decision.

## Dead ends / cautions

- `copy_solution=false` without a device response yields zero/wrong stress.
- Unlocking validation-only bracket options would silently ignore model
  parameters.
- Do not rerun old-stack elasticity pairs; the production path supersedes 3D.
- Do not treat untracked `results/` as evidence or delete it without a user
  decision.
