# T5.B-reuse: 3D stress-bracket operator reuse / solve-region D2H (slug: t5b-operator)

Date: 2026-12-23. Direction: identify the exact minimal safe code change for
`PortableElasticityQ1<3>` operator/setup reuse and, if feasible, state handling
/ device-side contraction, preserving API/behavior. **No production code edited
in this direction** (two scratch edits to `PortableElasticityGmsh.{hpp,cc}`
were reverted; tree is clean except untracked `.swarm/` and `results/`).

## Headline: setup reuse is already in the tree; the only gap is solve D2H

1. **Operator/setup reuse already exists in the production driver.**
   `Models/LBracketStress3DOptimization.cc:39-41` constructs one
   `LBracketStress3DEvaluator` before the optimization loop; every initial and
   backtrack evaluation goes through `evaluator.evaluate(...)` at `:41` and
   `:134`. `LBracketStress3D.cc:88-90` builds the single
   `PortableElasticityQ1<3>` in the evaluator constructor (`Impl` owns it at
   `:39`), and `evaluate()` calls `portable->set_stiffness` (`:166`) and
   `portable->solve` (`:211`, `:316`) on that same object. This was introduced
   in commit `098cccbe` ("Make stress bracket CUDA replay deterministic with
   opt-in coloring"), which also made `LBracketStress3DOptimization.cc` stop
   calling the free function `evaluate_l_bracket_stress_3d(...)` per evaluation.
   - Measured confirmation (`.swarm/t5b-profile.md`,
     `build/t5b-profile/profile-3d-bracket-cuda.json`, 20×20×2, 2 updates):
     `topd2.elasticity.setup.calls == 1`, `setup.h2d_bytes == 478336`.
   - The archived `docs/assets/data/portable-production-profile-20261220/before/profile-elasticity-3d-cuda.json`
     (3 setup calls, 1,435,008 B) predates `098cccbe` and is stale; so are the
     "3D bracket rebuilds setup per evaluation" claims in
     `benchmarks/portable-production-profile.md`, `.swarm/REPORT.md` (line 63),
     `.swarm/device-residency.md` (gap 2), and `.swarm/bracket-responses.md`
     (ranked gap 1). No code change is needed for setup reuse; only a
     refreshed profile/benchmark note and a regression assertion.
   - The free function `evaluate_l_bracket_stress_3d` (`LBracketStress3D.cc:101-108`)
     still creates a fresh evaluator per call, but only tests call it
     (`tests/test_l_bracket_stress_3d.cc:43,75,90,127-128`), not the app.

2. **What remains for T5.B-reuse is the 128,304 B solve-region D2H**
   (`solve.calls == 6`, `h2d == d2h == 128,304 = 6 × 2673 DoF × 8 B`,
   `energy.d2h == 12,288 = 3 × 512 cells × 8 B`, `coefficients.h2d == 12,288`),
   caused by `copy_solution = true` on `LBracketStress3D.cc:211` and `:316`.

## Why naive `copy_solution = false` is not possible (dead end, confirmed)

`LBracketStress3D.cc::evaluate` needs the host state for four things:
- `result.compliance = rhs * solution` (`:215`) — **can** be replaced with
  `portable->state_work()` (device inner product already exists,
  `PortableElasticityGmsh.cc:272`; precedent `ElasticityGmshOptimization.cc:582`);
- host `FEValues` stress sampling `solution(indices[i]) * symgrad_shape(i,q)`
  (`:229-285`);
- host `adjoint_rhs` rebuild `weights × strain_gradient · symgrad_shape(i,q)`
  (`:298-314`);
- host per-cell `cross_energy` of `solution` and `adjoint` (`:323-347`; note
  `:344` already overrides `energy` with `portable_energy` but not
  `cross_energy`).
`state_work()` alone removes no D2H. Changing `copy_solution` default, or
dropping it while still reading host `solution`, would produce a wrong answer
(zeros) — the cells would silently sample `solution(indices[i]) == 0`. Also,
do **not** move the D2H into a new region (`topd2.elasticity.response`) to
make `--require-resident` pass: the bytes are unchanged, so that would game the
checker, not reduce transfers.

## Feasibility of a true device-side response (assessed, not implemented)

A fully device-resident stress response is feasible but is a new kernel, not a
minimal change. The portable operator exposes `Portable::MatrixFree::cell_loop`
over the device `state`; in a cell functor (same shape as `Cell`,
`PortableElasticityGmsh.cc:30-61`) `FEEvaluation::read_dof_values(state)` +
`evaluate(gradients)` gives the physical `get_symmetric_gradient(q)` at every
QP, and `get_dof_value(j)` / `submit_symmetric_gradient` / `integrate` /
`distribute_local_to_global` give the transpose (adjoint RHS). Needed pieces:
1. sample mask/coordinates per cell: either re-use `data->precomputed_data[0].q_points`
   (already updated: `options.mapping_update_flags` includes
   `update_quadrature_points`, `:141`; `data_host.q_points` gives host copy) or
   hard-code the affine cell centers in the functor;
2. a device KS max/sum-exp reduction over the sample values (per-QP values and
   6-entry gradient tensors written to a device field, ~512×8×49 doubles for
   20×20×2) — host weights are not needed if the reduction is device-side;
3. an adjoint RHS `DeviceVector` filled from the device weights by the
   transpose functor, so `solve()` needs a new **device-RHS entry point**
   (`solve_device(const DeviceVector &rhs, DeviceVector &x, ...)`) because the
   current `solve()` at `:217-225` takes host `Vector<double>`;
4. a cross-energy functor reading both `state` and `adjoint` (`Energy` at `:82`
   only reads one vector and already computes `2μ|ε|² + λ(tr ε)²`, i.e. it
   would give the wrong contraction if `state` were replaced by `adjoint`; the
   cross-energy `2μ ε_u:ε_a + λ tr ε_u tr ε_a` needs a separate functor);
5. only the per-cell gradient (512 doubles = 4,096 B) and scalar KS/compliance
   need D2H.
Expected scope: ~150–250 new lines in `PortableElasticityGmsh.cc` plus a
portable branch in `LBracketStress3D.cc`; the non-portable assembled path is
untouched. This is larger than the "operator/setup reuse" task and must be
parity-audited on both builds.

## Exact minimal safe proposal (ordered, each step independently testable)

**Step 0 — pin the existing setup reuse (no production code change).**
- Add a short `tests/test_l_bracket_stress_3d_optimization`/profile note or a
  new small CTest that runs the direct pilot CLI with
  `TO_D2_PORTABLE_PROFILE` on CUDA and asserts `topd2.elasticity.setup.calls == 1`.
  Existing `tests/test_l_bracket_stress_3d.cc:93-101` already constructs one
  evaluator and re-evaluates three densities; it proves reuse *within one
  evaluator* but not that the optimizer reuses it. A cheaper alternative than
  a profiler test: add a 3-evaluation `LBracketStress3DEvaluator` block to
  `tests/test_l_bracket_stress_3d.cc` (already there) and add a comment in
  `LBracketStress3DOptimization.cc:39` that one evaluator per run is required;
  the source-level assertion is `grep`-able.
- Update the stale "3 setup calls" wording in
  `benchmarks/portable-production-profile.md` and `.swarm/REPORT.md` to the
  measured `setup.calls == 1`, marking the old JSON as pre-`098cccbe`.

**Step 1 — minimal no-API-change cleanup in `Models/LBracketStress3D.cc`.**
- Line 215: `result.compliance = portable ? portable->state_work() : rhs * solution;`
  (matches `ElasticityGmshOptimization.cc:582`, keeps assembled path; removes
  one host dependence and is exactly equal for the portable path because
  `state_work()` is `rhs * state` in the operator).
- Line 216 (`constraints.distribute(solution)`) and the host sampling stay; no
  behavior change, parity identical (value within solver tolerance 1e-10).

**Step 2 — optional, bounded, parity-preserving device contraction API.**
The smallest useful device primitive that shrinks host work without touching
KS/adjoint semantics is **not** a per-cell state contraction (the state is only
21 KB; any per-cell/QP contraction field is larger). The honest next step is the
full kernel of the preceding section, which is exactly what `.swarm/bracket-responses.md`
called "a device-side response primitive". Recommendation: land Step 0+1 and a
refresh of the profile note first; schedule the kernel as its own bounded
change with a *before/after* CUDA profile and a parity CTest on both builds.

**Step 3 — profile/checker hardening (optional).**
`tools/check_portable_case_profile.py:18-19` requires `solve.h2d_bytes > 0`; a
fully device-resident bracket would legitimately have `solve.h2d == 0` and
`setup`/`coefficients`/`energy` nonzero. If the kernel lands, relax that check
only with a deliberate synthetic test in `tests/test_portable_case_profile.py`
(and keep the current files passing).

## Build/test status observed (bounded, under 4 GiB, --parallel 1)

- `python3 tools/cmake_build.py build/repo-cuda --parallel 1` was attempted to
  refresh the CUDA tree; it rebuilt `topd2` and the 3D bracket tests
  (`--target topd2 test_l_bracket_stress_3d test_l_bracket_stress_3d_optimization`
  succeed) and **fails on an unrelated target** `test_elasticity_mbb`
  (`CMakeLists.txt:198-199`: links `Models/Elasticity.cc` without
  `Models/PortableElasticityGmsh.cc`; undefined
  `topd2::PortableElasticityQ1<2>::...`). This is a pre-existing CMake
  omission for that target only; `topd2` and the bracket tests link fine, and
  `test_elasticity_mbb` is a Serial test. The CUDA `topd2` was relinked by this
  attempt (mtime 09:52), i.e. binaries in `build/repo-cuda/projection-bin/`
  are current with `HEAD` + this clean tree.
- `build/repo-cuda/projection-bin/topd2` + `test_l_bracket_stress_3d` +
  `test_l_bracket_stress_3d_optimization` built; did not run a long
  optimization trajectory (per instruction). The Serial tree was not
  rebuilt; its previous binaries (`build/repo-serial/projection-bin/topd2`)
  remain from the earlier profile run.

## Open gaps / notes

- Refreshing the archived profile (`docs/assets/data/portable-production-profile-20261220/`)
  or adding a resident 3D bracket profile requires a CUDA profile run
  (`KOKKOS_TOOLS_LIBS=build/portable_case_profile.so`); the tool is already
  built and the command is in `.swarm/t5b-profile.md` §2. I did not commit a
  new archive.
- The profiler cannot separate state vs adjoint D2H inside `solve`; a real
  kernel would split them when it removes them.
- Do not cite `.swarm/t5b-profile.md` line 56's "1,435,008/3 = 478,336 exactly"
  as a claim about current code; it is a coincidence of the old 3-setup archive.
- Concurrent swarm edits (reporting/tests direction) left uncommitted
  `CMakeLists.txt`, `.gitignore`, `PLAN.md`, `docs/results.html`,
  `benchmarks/*.md`, `tools/audit_site_links.py` and
  `tests/test_portable_*.py` changes in the worktree; they are unrelated to
  this direction (`tests/test_portable_case_profile.py` passes: 9 tests OK).
  The `test_elasticity_mbb` link failure (missing
  `Models/PortableElasticityGmsh.cc` in its source list) is a pre-existing
  one-line CMake bug that could be fixed independently
  (`CMakeLists.txt:198-199`).
