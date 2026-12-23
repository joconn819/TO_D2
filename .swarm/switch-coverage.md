# switch-coverage: production portable switch matrix audit (2026-12-23)

## Approach
Read `tools/portable_switch_coverage.py`, `tools/c3_manifest_coverage.py`,
`tools/run_portable_q1.py`, `tests/check_production_portable_switches.py`,
`tools/run_portable_case_scale.py`, `tools/run_portable_scale.py`,
`benchmarks/{portable-switch-coverage,production-portable-switches,portable-scale-protocol,
portable-scale-results,production-portable-elasticity-scale,production-portable-heat-scale,
portable-production-profile,portable-heat-q1,portable-bracket-3d}.md`, PLAN.md Stage 5
checkpoints and the archived JSON under `docs/assets/data/portable-switch-screen-20261216/`,
`production-portable-{heat,elasticity}-scale-20261220/`, and `build/repo-{serial,cuda}/projection-bin`.
No long runs performed; only static reads plus Python checks of archived JSON and hashes.

## Current binary / archive state
- Builds exist: `build/repo-serial/projection-bin/{topd2,portable_heat_q1,portable_elasticity_q1}`
  and the CUDA equivalents. `topd2` was rebuilt Dec 23; the four `portable_*_q1` binaries are
  still the Dec 16 build used by the screen (hashes 34be3812.., 40b20191.., 1c5c2768.., 907ffe81..),
  so a fresh screen would NOT exercise the current `topd2` production path.
- `tools/portable_switch_coverage.py` is unchanged since Dec 16; it imports `AXES` from
  `c3_manifest_coverage.py`, which changed Dec 21 (added `regularization_schedule` to CPU_AXES
  only; `AXES` tuple is unchanged: 2×7×6×4 = 336 configurations). `screen_cases()` selects 42
  rows and local recomputation confirms the 42 archived rows still cover every pair:
  optimizer×mapping 14/14, ×material 12/12, ×regularization 8/8, mapping×material 42/42,
  mapping×regularization 28/28, material×regularization 24/24 (128 pair entries).

## What is already qualified
1. **Small-fixture pairwise scientific switch screen (42 screens, 336 fields)** — archived
   `docs/assets/data/portable-switch-screen-20261216/summary.json`, all `return_code == 0`;
   `coverage.json` reports `completed_screens: 42, missing_scientific_pairs: []`. Max backend
   objective gap 0, max centered-gradient gap 1.86e−12, max state residual 1.10e−12. 12 robust
   rows (96 fields) passed ordering + dilated-volume checks. Fixtures are standalone
   `portable_heat_q1`/`portable_elasticity_q1` boxes, 120 s per fixture / 1800 s total caps.
2. **Production `topd2` 3-stack × 4 physics/dim integration (3 updates)** — 12 stacks
   (`default`, `ramp_mma`, `robust_phase_mma`) × {heat, elasticity} × {2D, 3D} on both backends
   vs assembled direct reference. Archived `production-portable-switches-20261220`: max objective
   gap 5.1e−11, max density gap 2.99e−8, max volume gap 1.2e−14.
3. **Production row-bound production portable scale (20-update default stack)** —
   archived `production-portable-heat-scale-20261220` (512×256 and 40³, both accepted, parity
   gaps 3.67e−11 / 9.96e−12, design gaps 1.05e−9 / 6.20e−12), and
   `production-portable-elasticity-scale-20261220` 64×32×32 (both accepted, parity 8.24e−13 /
   5.96e−8). 2D elasticity 512×256 has only a passing pilot (Serial 303.4 s projects 6067 s > 3600 s
   gate; CUDA 120.9 s) and the paired 20-update run was skipped.
4. **High-cost 20-update scale (older standalone `portable_*_q1` path)**:
   `portable-highcost-heat3d-20261216` (both accepted, gap 1.45e−12) and
   `portable-highcost-heat2d-20261216` (both accepted, gap 1.53e−12). High-cost elasticity
   (both dims) had accepted pilots but Serial >180 s → 20-update pairs skipped.
5. **Device-residency profiling** — heat solve-region D2H copies 0 for both dims after the
   compliance-only retention change; stress/temperature and bracket responses still copy state;
   heat and 3D bracket rebuild setup per evaluation.

## Exact gaps (missing production switch matrix)
The production matrix axes are much wider than the small-screen `AXES`. The following cells have
**no** production `topd2` qualification:
- **Optimizer**: only OC is 20-update qualified at scale (default stack); **MMA is not
  qualified at production scale** for any physics/dim beyond the 3-update `ramp_mma` /
  `robust_phase_mma` integration rows. No GCMMA portable handles.
- **Mapping**: only `identity` (default stack) and the `three_field_projected` robust
  `robust_phase_mma` 3-update row are qualified; `one_field_sensitivity`, `two_field_density`,
  `single_fixed`, `single_continued`, `robust_fixed`, `robust_continued` are screen-only.
- **Material**: only `SIMP_linear`/`SIMP_fixed` default and 3-update `RAMP_*` continuation rows;
  SIMP continuation and RAMP fixed schedules are not production-qualified at scale.
- **Regularization**: none and phase-field only in the 3-update stack; gradient and double-well
  not covered in the production matrix. **Regularization schedule** (`fixed` vs `continued`) is
  absent from `AXES` entirely (the Dec 21 CPU-axis extension was never mirrored into the portable
  screen).
- **Solver / operator**: only `CGJacobi` with `automatic` preconditioner and the assembled direct
  reference. No `CG`, `CGSSOR`, `CGMG`, or explicit preconditioner rows; no `matrix_free`
  (non-portable) cross-check; no preconditioner axis.
- **`filter_storage`** (`csr` vs `on_the_fly`) absent from the portable matrix; only CPU C3
  large probes cover that tradeoff.
- **Output / realization / checkpoint**: `optimization_only` vs `normal` output, realization,
  restart/checkpoint states absent from the portable matrix.
- **Production scale**: default-stack 20-update only; high-cost stack at scale only on the
  older standalone binary; 2D elasticity 512×256 full gate open; no convergence-qualified
  (change-tolerance-stopped) portable scale run at all (all fixed-budget).
- **Case coverage**: portable matrix is boxes/cantilevers only (plus imported Gmsh and 3D
  bracket pilots in separate reports); multi-load, stress/displacement constraints, regional
  roles/materials, plane-stress Gmsh, variable Poisson, A/B supports are not represented.
- **Coverage bookkeeping bug/gap**: `portable_switch_coverage.py` is not a CTests-unittest target
  (no test imports it; only `tests/test_c3_coverage.py` covers `c3_manifest_coverage`). Also
  `coverage()` reads `r["settings"][a]` and `r["return_code"]`, so a rerun against current
  `c3_manifest_coverage.AXES` is consistent, but the script has no `--only`/`--case` filter and no
  way to extend to the wider production axes. Screen runs still call `portable_*_q1` binaries
  (Dec 16), not `topd2`, so they do not track current production code.

## Recommended next bounded cases/commands
1. **Refresh small screen against current sources** (safe, ~≤1800 s cap, no new binaries needed):
   `LD_LIBRARY_PATH="$CUDA_ROOT/lib64" python3 tools/portable_switch_coverage.py --serial-dir build/repo-serial/projection-bin --cuda-dir build/repo-cuda/projection-bin --output build/portable-switch-rescreen-20261223 --time-limit 1800`
   but first rebuild `portable_heat_q1`/`portable_elasticity_q1` via `python3 tools/cmake_build.py <build> --parallel 1` so the screen hashes match current sources, and keep the 120 s/fixture cap.
2. **Extend the production 3-update stack check** with a bounded matrix over the missing
   `topd2` axes: add `single_fixed`, `robust_fixed`, `one_field_sensitivity`,
   `two_field_density` mapping rows and `gradient`/`double_well` regularization rows to
   `tests/check_production_portable_switches.py` STACKS (≤ 8×4 grid, 3 updates, assembled vs
   `matrix_free_portable`, each ~1 s). Command:
   `python3 tests/check_production_portable_switches.py --executable build/repo-serial/projection-bin/topd2 --backend serial --output build/prod-switch-ext-serial.json`
   (repeat CUDA). This closes the mapping×regularization×material gaps at integration size.
3. **MMA production-scale parity**: run one bounded 20-update MMA default-stack case per
   physics/dim through `tools/run_portable_case_scale.py`-style runner (pilot first; if Serial
   pilot ×20 > 3600 s, record ineligible as with 2D elasticity). For 2D heat this is already
   feasible (default OC was 126 s pilot); use `--case heat-2d`.
4. **High-cost elasticity gate**: the archived pilots show Serial 568.64 s (2D) and 183.47 s (3D)
   vs 180 s threshold. Either raise eligibility only for a bounded 2-update comparison or record
   the skipped gate explicitly; do not run a 20-update high-cost elasticity pair without a new
   protocol decision.
5. **Convergence qualification**: none of the portable scale runs stopped on `change_tolerance`;
   next bounded experiment should be a 20–50 update default-stack run with a small `change_tolerance`
   to separate fixed-budget from convergent behavior (2D heat has the most headroom; 3D
   elasticity 1042 s for 20 updates already implies ≳50 min per backend).
6. **Bookkeeping**: add a portable-matrix inventory JSON/table (axis × value × evidence) and a
   focused Python test for `portable_switch_coverage.py` (`screen_cases()` length 42 and pair
   coverage from archived summary) so the `AXES` drift is caught.

## Risks / dead ends
- Screen archive is from `source_revision 8f535b68` with `source_dirty: true` and old binaries;
  it is not reproducible verbatim against today's build and does not exercise `topd2`.
- `c3_manifest_coverage.AXES` changed after the screen was published; the current script still
  happens to select the same 42 rows, but this is coincidental — any future axis edit silently
  changes the selected set with no version pin or test.
- The screen explicitly does not cover higher-order combinations, alternate solvers/storage,
  checkpoints, realization, or Stage 2 switches — stating "all 42 pass" must not be read as
  production matrix qualification.
- Production scale timings overlap builds/other jobs and the device sampler can miss peaks;
  they do not establish isolated speedup or memory validity.
- 2D elasticity 512×256 default stack fails the 3600 s projection gate; do not rerun or scale it
  without a protocol change.
- Device-resident response/stress adjoints remain host-side; portability claims are limited to
  state solves and compliance energy.
