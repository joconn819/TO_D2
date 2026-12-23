# Device residency / transfer-profile audit (slug: device-residency)

## Scope
Audited `Models/PortableElasticityGmsh.cc`, `Models/PortableHeatQ1.cc`,
`tools/portable_case_profile.cc`, `tools/check_portable_case_profile.py`,
`benchmarks/portable-production-profile.md`, the `PLAN.md` Stage 5 entries,
and the callers (`Models/Heat.cc`, `Models/Heat3D.cc`, `Models/Elasticity.cc`,
`Models/Elasticity3D.cc`, `Models/ElasticityGmshOptimization.cc`,
`Models/LBracketStress3D.cc`).

## What the code actually does
- Both operators have the same shape: one `Portable::MatrixFree` per object,
  device Kokkos views for coefficients and cell energies, `DeviceVector`s for
  state/rhs/residual/scratch/correction/refinement, and a `DiagonalMatrix`
  preconditioner recomputed only when `diagonal_ready == false`.
- `solve()` always: copies the host `rhs` H2D, zeroes state, CG with up to 4
  restart attempts, then (if `copy_solution`) copies the state D2H. There is no
  entry point that takes a device RHS or returns a device state.
- `state_work()` is a device inner product; `unit_energies()` always does a D2H
  copy of the cell-energy view.
- `set_stiffness` / `set_conductivity` copy the whole cell vector H2D **and
  always invalidate `diagonal_ready`**; `set_constitutive_coefficients`
  reallocates + re-copies mu/lambda every call.
- `PortableHeatQ1` has no `TOPD2_*_COLORING` switch and no constitutive path;
  `PortableElasticityQ1` opts into graph coloring via
  `TOPD2_ELASTICITY_COLORING=0/1` (throws on other values).

## Measurements (CUDA, RTX 4060 Laptop, single thread, 300 s cap)
Tool built with
`c++ -std=c++17 -O2 -shared -fPIC -I build/kokkos-cuda-install/include
tools/portable_case_profile.cc -o build/portable_case_profile.so`.
Scripts copied to `/tmp/opencode/dr-*.json`; raw profiles in
`build/dr-*.json`.

| Case | setup calls | solve calls | solve H2D | solve D2H | checker |
|---|---:|---:|---:|---:|---|
| 2D heat mean-temp response 16×16, 2 upd | 3 | 6 | 13,872 B | 13,872 B | fails `--require-resident` |
| 2D heat mean-temp response 64×64, 2 upd | 3 | 6 | 202,800 B | 202,800 B | fails |
| 3D L-bracket stress 20×20×2 CG-Jacobi, 2 upd | 1 | 6 | 128,304 B | 128,304 B | passes default |

- 16×16 → 64×64: solve bytes scale 36× with cells (16,384 steps); setup H2D
  186,240 B → 2,974,080 B (16×); `outside` H2D 56.7 MB for 64×64.
- The 2D response case reports `coefficients` 3 calls and `solve` 6 calls for
  the 3 design evaluations (state + adjoint each); `check_portable_heat_responses.py`
  confirms each evaluation builds a fresh `PortableHeatQ1`
  (`setup.calls == evaluations`).
- 3D stress 20×20×2 reused setup once (`setup.calls == 1`, 6 solves) as the
  report claims; 2D Gmsh also `setup.calls == 1` (archived).
- `check_portable_heat_responses.py --backend cuda` passes again:
  2D gap 6.95e-16 objective / 4.16e-16 design, 3D 9.63e-16 / 1.67e-16.

## Gap assessment
1. **Response paths still round-trip state every evaluation.** Heat
   mean/KS temperature and elasticity stress each copy solution D2H because
   `Heat.cc`/`LBracketStress3D.cc` sample the state with host `FEValues`.
   This is the main source of solve D2H; energy also D2H (6,144 B at 16×16).
2. **Setup reuse is uneven.** Heat rebuilds `PortableHeatQ1` per evaluation in
   both 2D (`Heat.cc:2720`) and 3D (`Heat3D.cc:542`) and
   `ElasticityGmshOptimization.cc:391` builds once per optimization (good),
   but `Elasticity.cc:1323`/`Elasticity3D.cc:642` build inside each evaluation.
   Only the 3D bracket evaluator and 2D Gmsh reuse.
3. **Diagonal invalidation is coarse.** After the first evaluation every
   `set_stiffness` invalidates Jacobi, so each update pays a full
   `compute_diagonal` cell loop. Recomputing is required when coefficients
   change, but the operator cannot skip it for fixed coefficients and cannot
   reuse a diagonal across multiple RHS in one evaluation except via
   `diagonal_ready`.
4. **No device-side response hook.** To stop solve D2H, the operator needs a
   device-space unit-energy / cell-integral / response-variation primitive
   (or expose `device_state()`), so host responses do not force
   `copy_solution = true`. `state_work()` already proves the pattern.
5. **Profiler sees only explicit Kokkos deep copies.** The JSON comments in the
   report note this; `rebuilds` of setup and `copy_solution` are not separately
   tagged, so a reader cannot see transfer purpose. `topd2.*.solve` merges
   state+adjoint transfers.
6. **No profile regression test.** `tools/check_portable_case_profile.py` is a
   CLI-only checker; nothing in `tests/` exercises it on synthetic JSON, and
   nothing asserts setup-call reuse counts.

## Recommended small next step (highest ratio, low risk)
Add a **profile-schema/regression unit test** plus one **setup-reuse parity
path** rather than a new device kernel:

- New `tests/test_portable_case_profile.py` (pure Python, no build): load
  `tools/check_portable_case_profile.py`'s `check()` on synthetic dicts that
  (a) satisfy resident, (b) contain solve D2H and require rejection with
  `--require-resident`, (c) contain a missing phase and invalid counts. Also
  assert `setup.calls` for reused-operator fixtures.
- Small code change: in `Models/Heat.cc` / `Models/Heat3D.cc`, hoist the
  per-evaluation `PortableHeatQ1` construction when the driver already owns
  one (the 2D heat optimization loop already has a `portable` shared_ptr in the
  same scope as the evaluator for compliance-only); or, minimal: make
  `set_conductivity` accept an unchanged coefficient vector and skip H2D/
  diagonal invalidation when identical (compare host cache). Expected files:
  `Models/PortableHeatQ1.cc`, `Models/PortableElasticityGmsh.cc` (+ optional
  `set_stiffness(..., bool state_unchanged)`), plus test above.
- Validation: rebuild CUDA serialized; run
  `check_portable_heat_responses.py --backend cuda`, then the two profile
  commands in the report (`heat-l-shaped-portable-32x32` 2D and the 3D bracket)
  and confirm `setup.calls` drops for reused evaluators without changing
  objective/design histories beyond existing gaps.

## Dead ends / counterpoints
- Do **not** simply change `copy_solution` default: host `FEValues` responses
  need the host vector; profiler `require_resident` would then pass for the
  wrong reason. The fix must supply a device-side response or accept the host
  round-trip; this was not attempted since it touches `Heat.cc` interface.
- `--require-resident` is correctly *failing* for current response cases; it is
  not a bug in the checker. The report only claims compliance-only residency.
- Serial Kokkos has no tools support (dynamic tools disabled), so the tool
  cannot be validated in the Serial build; no synthetic Serial check possible.
- Re-running `check_portable_heat_responses.py` reproduced earlier gaps, so no
  regression exists in the current tree; the response D2H is expected design.
- Could not find an existing helper to inject a device RHS; `solve()` signature
  is host-vector-based in all callers.
