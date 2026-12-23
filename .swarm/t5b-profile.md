# T5.B-reuse validation: 3D bracket operator reuse / residency profile (slug: t5b-profile)

Date: 2026-12-23. No production code edited. Profiles and outputs under
`build/t5b-profile/`; case driver: `tools/topd2.py`, tool:
`tools/portable_case_profile.cc` (`build/portable_case_profile.so`, Dec 23 09:37,
Kokkos CUDA headers), checker: `tools/check_portable_case_profile.py`.

## 1. What the current code does (exact, from source)

- **Production driver already reuses one operator.**
  `Models/LBracketStress3DOptimization.cc:39` constructs a single
  `LBracketStress3DEvaluator` before the loop and calls `evaluator.evaluate(...)`
  per trial step (line 41 initial, line 134 each accepted backtrack).
  `LBracketStress3D.cc:88-90` creates the single `PortableElasticityQ1<3>` in the
  evaluator constructor, so `setup.calls == 1` for the whole 2-update run
  (3 evaluations = initial + 2 iterations, 6 solves = state+adjoint each).
  `tests/test_l_bracket_stress_3d.cc:93` also reuses one evaluator for 3 evaluations.
  The free function `evaluate_l_bracket_stress_3d(...)` (`LBracketStress3D.cc:101-108`)
  builds a fresh evaluator per call, but only tests (lines 43, 75, 90, 127-128) use it,
  not the app driver.
- **So the archived "3 setup calls" 3D bracket profile and the
  `benchmarks/portable-production-profile.md` / `bracket-responses.md` claim of "setup
  rebuilt per evaluation (3 setup calls)" are stale for the current tree.** The Dec 20
  archived JSON (`docs/assets/data/portable-production-profile-20261220/before/profile-elasticity-3d-cuda.json`)
  is consistent with the old free-function path.
- **The real remaining gap is solve-region state D2H, not setup.** `LBracketStress3D.cc:211`
  and `:316` call `portable->solve(rhs, solution, 1e-10, 10000, true)` with
  `copy_solution = true`, then sample stress with host `FEValues` (`:229-285`),
  rebuild host `adjoint_rhs` (`:298-314`) and `solve` again with `true`. Each solve
  copies the RHS H2D and the state D2H; `unit_energies()` (`:217`) copies cell
  energies D2H; `set_stiffness` (`:166`) copies coefficients H2D and invalidates the
  Jacobi diagonal.
- Operator reuse caveat that will block a naive "zero solve D2H" change:
  `set_stiffness` (`PortableElasticityGmsh.cc:179`) does a full H2D coefficient copy
  inside the `coefficients` region, and `solve()` (`:221`) copies the host `rhs`
  H2D inside `solve`. `check_portable_case_profile.py:18-19` requires
  `solve.h2d_bytes > 0`, so a fully device-resident 3D bracket that stays inside one
  `topd2.elasticity.solve` region for both state and adjoint would have
  `solve.h2d_bytes == 0` and fail the current checker unless RHS H2D is made outside
  the solve region or the checker is relaxed by deliberate test (compare the 2D/3D
  heat residency design: compliance was evaluated with a device contraction but
  RHS still copied H2D before the region).

## 2. Commands

Build the tool (same as `benchmarks/portable-production-profile.md`):

```sh
c++ -std=c++17 -O2 -shared -fPIC -I build/kokkos-cuda-install/include \
  tools/portable_case_profile.cc -o build/portable_case_profile.so
```

CUDA profile run (Serial Kokkos has dynamic tools disabled, so profile only CUDA;
`--backend cuda` is required by `App/main.cc:3834` for the CUDA build):

```sh
export KOKKOS_TOOLS_LIBS="$PWD/build/portable_case_profile.so"
export TO_D2_PORTABLE_PROFILE="$PWD/build/t5b-profile/profile-3d-bracket-cuda.json"
export LD_LIBRARY_PATH="$HOME/.local/cuda-13.3/lib64:${LD_LIBRARY_PATH:-}"
timeout 300 python3 tools/topd2.py run cases/l-bracket-3d-portable-ks-stress.json \
  --executable build/repo-cuda/projection-bin/topd2 --backend cuda \
  --output-dir build/t5b-profile/cuda
python3 tools/check_portable_case_profile.py build/t5b-profile/profile-3d-bracket-cuda.json \
  --physics elasticity            # default: passes (exit 0)
python3 tools/check_portable_case_profile.py build/t5b-profile/profile-3d-bracket-cuda.json \
  --physics elasticity --require-resident   # current: fails (exit 1)
```

Serial parity (no profiler needed):

```sh
timeout 300 python3 tools/topd2.py run cases/l-bracket-3d-portable-ks-stress.json \
  --executable build/repo-serial/projection-bin/topd2 --backend serial \
  --output-dir build/t5b-profile/out-serial-check
```

Direct pilot CLI used for the pair check (bypasses case JSON, same flags as the case):

```sh
build/repo-{serial,cuda}/projection-bin/topd2 --l-bracket-stress-3d-pilot OUT/pre \
  --nx 20 --nz 2 --iterations 2 --volume-fraction 0.4 --filter-radius 0.075 \
  --move-limit 0.02 --stress-upper-bound 174.23948949152148 --stress-scale 145.1995745762679 \
  --ks-parameter 2 --stress-aggregation volume_normalized_log_mean_exp \
  --operator-representation matrix_free --backend {serial,cuda}
```

Note: a `topd2.py` invocation from inside `build/t5b-profile` resolved the script
wrongly (`../../tools/topd2.py` with `pwd` = repo root works); run `topd2.py` from
the repo root.

## 3. Measured current profile (CUDA, RTX 4060 Laptop, 20x20x2, 2 updates)

Two run-to-run repetitions (`profile-3d-bracket-cuda.json`,
`profile-3d-bracket-cuda-rerun.json`) are identical in calls/bytes:

| Region | calls | H2D bytes | D2H bytes | H2D calls | D2H calls |
|---|---:|---:|---:|---:|---:|
| `topd2.elasticity.setup` | **1** | 478,336 | 0 | 9 | 0 |
| `topd2.elasticity.coefficients` | 3 | 12,288 | 0 | 3 | 0 |
| `topd2.elasticity.solve` | 6 | 128,304 | **128,304** | 6 | 6 |
| `topd2.elasticity.energy` | 3 | 0 | 12,288 | 0 | 3 |
| `outside` | 0 | 0 | 0 | 0 | 0 |

- `setup.calls == 1` (one operator per optimization, as the source says); the old
  archive had 3 setup calls / 1,435,008 H2D / 27 H2D copies. The new single setup
  costs 478,336 B H2D (9 copies) — 1,435,008/3 = 478,336 exactly (9 copies per setup).
- `solve` bytes are exactly the 6 host state copies: 6 x (RHS H2D + state D2H).
  `128,304 / 6 = 21,384 B` per solve = `potential_ndofs * 8`
  (2673 DoF: 21,384 = 2673*8). 6 solves = 3 evaluations x (state + adjoint).
- `energy` = 3 evaluations x 4,096 B cell-energy view (512 active cells x 8 B).
- `coefficients` = 3 x set_stiffness: 4,096 B per evaluation (512 cells x 8 B).
- Every explicit copy is inside a `topd2.*` region; `outside` is zero.
- Default checker: passes. `--require-resident`: fails with
  `ValueError: unexpected device-to-host transfer during solve` (exit 1).

Parity (direct pilot CLI, 512 cells / 2673 DoF, 2 updates): CUDA vs Serial final
density max abs diff `1.23e-13` (design), `5.50e-14` (physical density). History:
CUDA final compliance 6910.3180872272387 vs Serial 6910.3180872272769; KS stress
150.66797511290736 vs 150.66797511284469; residual ~1e-10 both. So the reuse path
is already parity-clean; the remaining work is purely residency.

## 4. Acceptance criteria for T5.B-reuse (suggested, small)

Target after reusing the operator and keeping state/adjoint resident where possible:

1. **Setup reuse (already true, pin it):** `topd2.elasticity.setup.calls == 1` and
   `setup.h2d_bytes == 478,336` for the 2-update `l-bracket-3d-portable-ks-stress`
   CUDA profile (currently 1 / 478,336). If the free function
   `evaluate_l_bracket_stress_3d` remains, add a profile/CTest asserting the
   optimization driver does not go through it (or hoist its evaluator into a
   test-only overload).
2. **Solve residency:** `topd2.elasticity.solve.d2h_bytes == 0` and
   `d2h_calls == 0`, with `solve.calls == 6` (state+adjoint per evaluation) and
   `solve.h2d_bytes == 128,304` still only RHS copies (the current checker requires
   `solve.h2d_bytes > 0`; if a device-side stress-response path moves the RHS H2D
   out of the region, relax that requirement deliberately in
   `check_portable_case_profile.py` and document it).
3. **No hidden host transfer:** `outside.d2h_bytes` must not absorb the removed
   solve D2H as an implicit copy in the neutral/Intel/Serial path; on CUDA require
   `outside` unchanged (0).
4. **Energy path:** if stress sampling still uses host `FEValues`, `energy` D2H
   (12,288 B) remains accepted and must be recorded as a known non-solve transfer;
   the checker's `--require-resident` only gates `solve`, so this is allowed.
5. **Parity:** 2-update CUDA vs Serial `design`/`density` CSV max abs diff <= 1e-12
   (current 1.23e-13 / 5.50e-14), compliance/KS gaps <= existing ~1e-13 relative;
   `tests/test_l_bracket_stress_3d` and `test_l_bracket_stress_3d_optimization`
   CTests pass on both builds (4 GiB cap, serialized build).
6. **Checker test:** `tests/test_portable_case_profile.py` should reject an
   elasticity profile with `solve.d2h_bytes > 0` under `--require-resident` and
   accept a synthetic resident profile with `setup.calls == 1`, `solve.calls == 6`.

## 5. Dead ends / notes

- Do not flip `copy_solution` to `false` without a device-side response: the host
  `FEValues` stress sampling, `constraints.distribute(solution)`, and
  `rhs * solution` compliance at `LBracketStress3D.cc:215-216` all read the host
  vector. A host contraction (the compliance-only heat precedent uses a device
  `state_work`) or an exposed device state is required first.
- Profiler cannot attribute copies to "state" vs "adjoint" vs "rhs"; the 6 solve
  D2H calls are state+adjoint sum (3 x 2 x 21,384 B). To prove per-call residency,
  split the solve region or add a second region label in a future tool change.
- Serial Kokkos has dynamic tools disabled, so there is no Serial profile; the
  current evidence is CUDA-only as the report says.
- The archived `before/profile-elasticity-3d-cuda.json` (3 setup calls) no longer
  matches current code; if cited, say it predates the driver-level reuse, or refresh
  the archive.
