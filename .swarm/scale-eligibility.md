# Scale eligibility audit (slug: scale-eligibility, 2026-12-23)

## Scope and method
Read PLAN.md Stage 5 entries, `benchmarks/portable-scale-results.md`,
`production-portable-elasticity-scale.md`, `production-portable-heat-scale.md`,
`portable-scale-protocol.md`, `scale-coverage-inventory.md`, the three scale
runner/comparator scripts, `portable_q1_options.hpp`, the two `portable_*_q1.cc`
drivers, the fixed scale case files, `tools/run_portable_scale.py`, and every
`execution.json`, parity JSON, and `run.log` in the `docs/assets/data` scale
archives. No long runs. One static smoke launch was killed immediately (see
"Agent hygiene"); no process remains active.

Key structural fact: the archived `portable_*_q1` binaries (`--scale U/D`)
**predate** the production `topd2` path. Their hashes (serial `1c5c2768…`
elasticity, `34be3812…` heat; cuda `907ffe81…`, `40b20191…`) are Dec 16 builds;
`topd2` was rebuilt Dec 23 (`60f06827…`, `329845be…`). Likewise the harnesses
diverge: `run_portable_scale.py` probes `portable_*_q1 --scale` (0.2/0.25/0.35/0.4
ledger limits), while `run_portable_case_scale.py` drives `topd2 run` with
`cases/*.json`. The two archives therefore cannot be mixed when judging
"newly eligible".

## Eligibility protocol (as implemented)
- `run_portable_scale.py`: pilot = 1 update, 600 s cap; full run = 20 updates,
  3,600 s cap; host RSS ≤ 4 GiB; sampled device ≤ 6 GiB (CUDA requires a
  non-zero sample); residual gate ≤ 1e−10 on every logged state row; volume
  ≤ 0.4+1e−10; `accept` requires `execution_space=Cuda` (CUDA) or Serial
  (Serial) marker. A full run requires a matching pilot (same executable sha,
  physics, backend, dimension, stack, export flags) whose `elapsed*20 ≤ 3600`.
- `run_portable_scale_suite.py`: full pair is skipped unless **both** pilots are
  accepted and each `elapsed*20 ≤ 3600`. The only gate on time is that 20×
  extrapolation; there is no per-backend exception. A different executable
  hash (rebuild) invalidates a pilot for `portable_*_q1`.
- `run_portable_case_scale.py` (production `topd2`): identity fields are
  executable sha, case-source sha, dimension, backend, physics; 20 updates
  require a passing pilot with `elapsed*20 ≤ 3600`; accepts when 21 state rows
  exist, all true residuals ≤ the case's `solver_options.relative_tolerance`
  (1e−8), volume ≤ 0.400000001, and (CUDA) sampled peak device > 0; 20-update
  cap 3,600 s, pilot 600 s. Note: this runner does **not** re-check that the
  pilot backend's executable hash matches the full run, and its acceptance
  tolerance is case-given (1e−8), unlike the `portable_*` 1e−10.
- `compare_portable_case_scale.py`: requires one accepted serial and one
  accepted cuda, equal dimension/updates/source sha/physics, matching history
  length and iteration ordering, and 21-row design ordering; passes when
  max relative objective gap ≤ 1e−4 and max absolute design gap ≤ 1e−4.
- `compare_portable_scale.py` (old portable-q1 stack) also compares CG counts
  and uses 1e−4 objective tolerance (no design gate in the 3 old summaries).

## Exact status table — production `topd2` path (the "case scale" path)

These are the only results that exercise the current `topd2` build. A "20"
entry means paired full runs passed comparison; "pilot only" means the full
pair was skipped by protocol.

| Physics | Dim | Grid | Serial 20-update | CUDA 20-update | Pair parity | Blocking reason |
|---|---:|---|---|---:|---|---|
| Heat | 2 | 512×256 | **PASSED** 1058.78 s, 466.4 MiB host, 4.98e−9 res | **PASSED** 693.60 s, 531.1 MiB host/334.0 MiB dev, 4.99e−9 res | 3.67e−11 pt gap, 1.05e−9 design gap — **passed** | none |
| Heat | 3 | 40³ | **PASSED** 91.11 s, 1154.6 MiB, 1.00e−8 res | **PASSED** 32.03 s, 1357.5 MiB/726.0 MiB, 1.00e−8 res | 9.96e−12, 6.20e−12 — **passed** | none |
| Elasticity | 2 | 512×256 | **NOT ELIGIBLE** (pilot 3000-CG cap: 303.37 s, projects 6067 s > 3600) | pilot passed 120.93 s (3000 CG cap), projects 2419 s | pilot-only parity 7.66e−13, 2.98e−8 design | Serial pilot projection 6067 s > 3600 s budget |
| Elasticity | 3 | 64×32×32 | **PASSED** 1042.74 s, 651.0 MiB, 9.99e−9 res | **PASSED** 176.17 s, 854.1 MiB/500.0 MiB, 9.98e−9 res | 8.24e−13, 5.96e−8 — **passed** | none |

So on the **production** path, 3 of 4 physics/dimension cells are fully
qualified; only **elasticity 2D (512×256)** is missing and is blocked by the
Serial pilot's 6,067 s projection against the 3,600 s budget. The original
Serial pilot hit the 1,500-CG cap (`elasticity-2d-serial-pilot-v2` 86.61 s,
"missing or invalid output", stop = CG convergence failure, 1500 iters,
residual 8.09e−3); the 3,000-iteration diagnostic passes in 303.37 s but is
still 20× over budget. "Execution-space energy update" fresh pilots (296.36 s
Serial, 119.80 s CUDA, gap 7.65e−13) still project 5927 s Serial — the
energy-kernel change is not sufficient to make 2D elasticity eligible. The
same 2D elasticity 512×256 has a known legacy CG-Jacobi failure (1,500 iters,
residual 0.00814235, benchmark `scale-coverage-inventory.md`) and the original
Serial 20-update was never run for that reason.

## Exact status table — old `portable_*_q1 --scale` path (Dec 16–20 stack)
Stack = identity mapping + SIMP + Jacobi, OC (default) or MMA high-cost with
robust projection/continuation/phase-field; these are **not** `topd2` cases.

| Physics | Dim | Grid | Default pilot / 20 run | High-cost pilot / 20 run |
|---|---:|---|---|---|
| Heat | 3 | 40³ | pilots pass; 20 run passed (Serial 261.12 s, CUDA 50.64 s, gap 1.40e−12) | pilots pass; 20 run passed (Serial 181.33 s, CUDA 109.71 s, gap 1.45e−12) |
| Heat | 2 | 512×256 | (production path above; old stack — no separate `portable_*` default archive) | pilots pass (Serial 159.08 s, CUDA 76.52 s); 20 run passed (Serial 1748.16 s, CUDA 653.72 s, gap 1.53e−12) |
| Elasticity | 3 | 64×32×32 | pilots pass **but Serial 183.20 s → 3664 s > 3600**; **full pair skipped** | pilots pass **but Serial 183.47 s → 3669 s > 3600**; **full pair skipped** |
| Elasticity | 2 | 512×256 | pilots pass **but Serial 548.64 s → 3650 s > 3600** and (older) CUDA 219.36 s → 4387 s; full pair skipped | pilots pass (Serial 568.64 s → 3791 s, CUDA 214.91 s → 4298 s); full pair skipped |

Eligibility math for the "newly eligible" candidates under the old stack:
- Elasticity 3D 64×32×32 default 183.20 × 20 = 3664 s (misses by 64 s, 1.8%);
  high-cost 183.47 × 20 = 3669 s (misses by 69 s). The **production** `topd2`
  3D elasticity **passed** at 1042.74 s Serial / 176.17 s CUDA, so this cell is
  already covered by the newer path — the skipped old-stack pair is superseded,
  not a real gap.
- Elasticity 2D 512×256 default 548.64 × 20 = 10973 s; high-cost 568.64 × 20 =
  11373 s; CUDA 219.36/214.91 → 4387/4298 s; all > 3600. Genuine blocker.
- In the old stack the elasticity 3D / 2D pilots passed parity but were
  "skipped" purely on 20× time projection, not on quality.

## Blockers (ordered)
1. **Elasticity 2D 512×256 Serial** — the only production gap. Pilot needs
   3,000 CG iterations; 303.37 s × 20 = 6067 s, 1.69× over the 3,600 s gate.
   Also the original 1,500-CG pilot fails (8.09e−3 residual). A 20-update
   Serial pair cannot be projected inside budget by this protocol.
2. **No fresh binaries** for the old `portable_*_q1 --scale` stack — Dec 16
   hashes only; any rebuild invalidates every pilot (identity includes
   executable sha) and `run_portable_scale_suite.py` would re-run pilots.
   "Newly eligible" runs are therefore undefined without a rebuild decision.
3. **Protocol ambiguity for cross-binary comparison** — `run_portable_scale.py`
   requires exact executable sha equality pilot↔full; `run_portable_case_scale.py`
   does not check backend pilot sha against the full run (it only records it),
   and it gates residuals at 1e−8 (case) vs 1e−10 (portable_q1). A "new run"
   should state which gate is authoritative.
4. **Fixed-budget, not convergence** — every passed 20-update result ended at
   `change_tolerance = 0` with `iterations = 20`; none demonstrates design
   convergence. The reports say this explicitly. Stage 5 convergence is still
   open for all four cells; the scale gate only certifies fixed-budget parity.
5. **Time provenance** — every archive notes overlapping builds/probes, so no
   timing is an isolated speedup. Eligibility uses wall time, so a rerun under
   load could flip a marginal cell (elasticity 3D old pilot was 183 s → 3664 s;
   a cleaner host would have made it eligible).
6. **High-cost defaults for elasticity** have no 20-update archive on either
   path (2D skipped, 3D skipped). Only the production default 3D elasticity
   (OC, own cases) passed. The high-cost elasticity stack is entirely unqualified
   at scale.

## Smallest defensible next scale run
**Recommendation: a production-path, 2D elasticity 512×256 Serial pilot with the
3,000-iteration diagnostic envelope, then a single 20-update Serial pilot pair
only if the projection check can be satisfied.** Concretely, the smallest
defensible next run is limited to the one open cell:

1. Reuse the archived 3,000-iteration diagnostic pilots
   (`elasticity-2d-serial-pilot-3000`, `elasticity-2d-cuda-pilot`) as the
   eligibility evidence — they already pass. Confirm the current `topd2` build
   (`60f06827…` serial / `329845be…` cuda) reproduces those pilots at 3,000
   CG. No full 20-update run is eligible because Serial projects 6067 s.
2. The only genuinely *new eligible* action available within protocol is the
   **heat 2D/3D + elasticity 3D production set** (already passed) — i.e. nothing
   new is eligible. So the defensible next run is a **re-pilot of elasticity 2D
   with a lower-cost solver setup** (e.g. re-enable the execution-space energy
   path pilots under the current build) to test whether the 303.37 s Serial
   pilot can fall below 180 s (the threshold for `elapsed*20 ≤ 3600`), not a
   20-update run.
3. Do **not** schedule a 20-update elasticity 2D pair until a Serial pilot is
   ≤ 180 s; do not reschedule the old-stack 3D/2D elasticity pairs because the
   production path supersedes them.

If a full-pair proof is demanded regardless of protocol, the least-cost
qualifying action is the **2D elasticity 512×256 CUDA-only 20-update** run
(pilot 120.93 s → 2419 s projected, inside 3600 s), which would at least
qualify the CUDA half; the Serial half remains blocked until the solver is
faster.

## Agent hygiene
During static audit I launched `portable_elasticity_q1 --scale 1 --dimension 2`
once (for a quick linkage check) without the budget wrapper. It was still
running at ~3 min; I killed it (SIGKILL, exit 137) and confirmed no
`portable_*_q1` process remains. No archive or output directory was written.
