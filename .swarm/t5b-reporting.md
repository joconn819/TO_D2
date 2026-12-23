# t5b-reporting — results-page/gate repair (2026-12-23)

## Commands and results

- `git status --short`: only untracked `results/` plus `.swarm/`; `git log` shows
  site reorg `d88d09d6`, coloring `098cccbe`.
- `python3 tools/audit_release_evidence.py` -> FAIL ("release evidence
  differs"). Diff against manifest: 3 changed reports
  (`benchmarks/bridge-topology-reference.md`,
  `benchmarks/l-bracket-optimized-peaks.md`,
  `benchmarks/l-bracket-optimized-refinement.md`) and 6 new bridge reference
  files (`docs/assets/data/bridge-reference-20261216/bridge-{2d,3d}*`).
  Inspected `git log -- <files>`: reports were intentionally updated in
  `556600c0`/`0c427ef0`; the 6 JSONs are the archived solid/stress reanalysis
  outputs from `0c427ef0`/`36194b70` under the already-listed `bridge` run
  artifact directory (`docs/assets/data/bridge-reference-20261216`) and are
  referenced by the bridge report. No unrelated drift.
- Refreshed `benchmarks/release-evidence-manifest.json` by recomputing the
  same inventory (equivalent to `--write`), 1728 files. Re-run:
  `python3 tools/audit_release_evidence.py` -> `1728 evidence files`, rc=0.
  `python3 -m unittest tests.test_audit_release_evidence -q` -> OK.
- Broken result link: `docs/results.html` section
  `#portable-gmsh-elasticity` linked
  `assets/data/portable-gmsh-elasticity-20261220/cuda/operator-test.log`;
  directory contains `cuda/portable-gmsh-cuda-test.log` (the CUDA operator-test
  log, sibling of `portable-bracket-3d`'s `portable-3d-cuda-operator.log`).
  Changed exactly that one `href` to
  `.../cuda/portable-gmsh-cuda-test.log`. HTML-only edit; no page rendering
  change.
- Added `tools/audit_site_links.py` (checks every local `href`/`src`, same-page
  `#anchor`, cross-page HTML anchors, duplicate ids; relative links resolved
  against the page dir then `docs/` for standalone probes). Result on current
  tree: `site links ok`, rc=0. On the pre-fix `results.html` it reports the one
  broken link. Added `tests/test_audit_site_links.py`; unittest OK.
  (A stricter "must stay inside docs/" rule failed on three legitimate
  `../cases/...` links; removed.)
- `.gitignore`: added `/results/` (85 MiB untracked Dec 10 BESO outputs, not
  referenced by any tracked report). `git status` no longer lists `results/`.
  Left the files in place; deleting them is a user decision.
- `docs/results.html` capability rows qualified (minimal text edits):
  - CUDA Kokkos design kernels: "CUDA stress replay exact only on two small
    fixed-budget brackets with opt-in coloring and a 300 s cap".
  - SAND SQP: appended "a CUDA-build heat SQP cross-build stop remains open
    (679 vs 536 updates)" (PLAN.md:98, benchmark 4.D.1 checkpoint).
  - CG + Jacobi/SSOR/matrix-free: "Assembled Q1/Q2 and portable matrix-free
    Q1; generic FEValues Q2 matrix-free is host-only" (Q2 FE state solve is
    CPU-side; `matrix_free_cpu` Q1-only).
- Protocol-limited stops recorded as such (not solver failures):
  - `PLAN.md` top checkpoint: paragraph with production 2D 512x256 elasticity
    (6067 s projected from 3,000-CG Serial pilot; 5927 s after energy update vs
    3600 s gate) and Dec 20 high-cost elasticity pilots (568.64 s 2D, 183.47 s
    3D on Serial, above the 180 s pilot threshold -> full pairs skipped).
  - `benchmarks/portable-scale-protocol.md`: same two cases called
    protocol-limited stops; do not rerun under this protocol without an
    explicit budget decision.
  - `benchmarks/production-portable-elasticity-scale.md`: new
    "Protocol-limited stops" section with the same facts.

## Not changed / needs user decision

- `docs/results.html` is the deployed website; per AGENTS.md it must be
  committed and pushed to `origin` (Pages) after edits. I did NOT commit or
  push; the edits are left in the worktree together with concurrent swarm
  changes (`CMakeLists.txt` tests, `tests/test_portable_*`, `tools/...`).
- Raising the 3600 s gate for the 512x256/high-cost elasticity cells or a
  CUDA-only 2D elasticity pilot remains a budget decision.
- The `.gitignore` entry leaves the 85 MiB `results/` files on disk; delete if
  desired.
- `tools/audit_site_links.py` is not wired into CMake; add as a CTest if the
  site is regenerated outside CI. Site HTML is generated (no generator found
  in repo that edits results.html; edits are manual).

## Other observations

- `#C3-normal-output` remains the only result section without an
  asset/report link (low priority, from plan-next).
