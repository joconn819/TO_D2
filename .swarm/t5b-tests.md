# t5b-tests — portable profile and switch-matrix unit tests (2026-12-23)

## Scope
Implemented the "bounded validation/test commit" item from `.swarm/REPORT.md`
without touching `results/`, CMake build products, or long-running builds.
Other worktree edits present concurrently (`docs/results.html`,
`tools/audit_site_links.py`) were not made by this direction.

## Changes made (minimal)
1. **New `tests/test_portable_case_profile.py`** (pure Python, no build):
   imports `check()` from `tools/check_portable_case_profile.py` and tests
   - resident solve profile accepted (solve H2D > 0, solve D2H == 0);
   - solve D2H rejected with `--require-resident` but accepted without it;
   - zero solve H2D rejected (`expected CUDA right-hand-side transfers`);
   - each of `setup/coefficients/solve/energy` missing -> `KeyError`;
   - wrong `--physics` prefix -> `KeyError`;
   - `calls < 1` or negative `host_region_seconds` -> `invalid <phase> region`;
   - negative `h2d_bytes/d2h_bytes/h2d_calls/d2h_calls` -> `invalid <phase> copy count`;
   - CLI exit status for resident / round-trip / non-required runs;
   - archived profiles under `docs/assets/data/portable-production-profile-20261220/`
     (after heat 2D+3D pass `--require-resident`; before heat 2D 19,992 B,
     elasticity 2D 28,512 B, elasticity 3D 128,304 B solve D2H fail it).
   Synthetic dicts written to temp files via helper; no archived files mutated.
2. **New `tests/test_portable_matrix_inventory.py`** (pure Python):
   - pins `c3_manifest_coverage.AXES` to the exact 4 axes/values and asserts
     `regularization_schedule` is absent (catches drift; Dec 21 CPU-axis
     extension must not leak into the portable screen);
   - `screen_cases()` returns 42 distinct rows covering every pair of all
     4 axes (2×7×6×4=336 grid; 42 greedy pairwise screens);
   - hard-pins the first five selected rows and all flags semantics
     (identity has no `--filter-radius`; `one_field_sensitivity` adds
     `--sensitivity-filter`; `robust_*`/`single_*` projection flags; material
     law/parameter/continuation; regularization hyphenation);
   - `coverage()` returns `completed_screens=42, missing_scientific_pairs=[]`
     for the full screen, and reports missing pairs for a partial/failed screen;
   - when the archive exists, asserts the archived
     `portable-switch-screen-20261216/summary.json` settings match
     `screen_cases()` exactly and `coverage(summary) == coverage.json`.
3. **`CMakeLists.txt`**: registered two CTests in the pure-Python unit block
   after `c3_manifest_coverage`:
   `portable_switch_matrix_inventory` (`tests/test_portable_matrix_inventory.py`)
   and `portable_case_profile` (`tests/test_portable_case_profile.py`).
   (6 added lines; no other changes.)

## Validation
- `python3 -m unittest tests.test_portable_case_profile -v`: 9 tests OK.
- `python3 -m unittest tests.test_portable_matrix_inventory -v`: 6 tests OK.
- Reconfigured existing trees (no compile): `cmake -S . -B build/repo-serial`
  and `cmake -S ../.. -B build/repo-cuda` both exit 0; both CTest lists contain
  the two new names (serial #110/#111, cuda #140/#141).
- `ctest -R "portable_switch_matrix_inventory|portable_case_profile"
  --output-on-failure` in both `build/repo-serial` and `build/repo-cuda`:
  2/2 passed in each (~0.3 s).

## Findings / evidence
- Current `AXES` and `screen_cases()` exactly reproduce the archived Dec-16
  summary (42 settings rows identical, all `return_code == 0`, coverage empty).
- Archived 2026-12-20 before-profiles confirm prior residency report: heat
  solve D2H 19,992 B (2D), 7,560 B (3D), elasticity 28,512 B (2D), 128,304 B
  (3D); after resident heat profiles show 0 solve D2H with 19,992/7,560 B H2D.
- `check()` has no explicit schema validation beyond the phase keys; missing
  keys surface as raw `KeyError`, which the tests pin (could be tightened to
  `ValueError` later if desired).

## Dead ends / notes
- No CTest JSON lint/format tool was run; pure-python tests are the repo style
  (`test_c3_coverage.py`, `test_scale_runner.py`), discovered in
  `CMakeLists.txt`'s `if(BUILD_TESTING)` block.
- Did not edit `tools/check_portable_case_profile.py` or
  `tools/portable_switch_coverage.py` (no behavioral change needed; tests pass
  against current behavior).
- Did not run full CTest suite or any build (outside bounded scope).

## Open gaps
- Only the pinned first 5 rows are in `PINNED_SELECTION`; full 42-row
  regression is anchored to the archived summary (skipped if archive absent).
- No positive test exercising `screen_cases` against a modified `AXES` copy
  (greedy selection change detection relies on the hard pin).
