# plan-next: Stage 5 checkpoint and results-page capability audit

Date: 2026-12-23. Scope: PLAN.md top checkpoints, docs/results.html capability
table and grouped index, archived evidence, git worktree. No files changed
except this recording.

## What was checked

- `git log -10`, `git status --short`, PLAN.md lines 1–260, 760–980,
  1867–1935, 1202–1590; site checks on docs/results.html.
- Full cross-link check of docs/results.html: 165 `results-index-card` entries
  and 165 `section.result-section` anchors match one-to-one; chip counts
  (19/21/28/14/17/18/25/11/12) equal the cards per group; no duplicate
  `id=`; 836 asset links resolve except **one broken link**:
  `docs/assets/data/portable-gmsh-elasticity-20261220/cuda/operator-test.log`
  in section `#portable-gmsh-elasticity` (the CUDA dir has
  `portable-gmsh-cuda-test.log`, not `operator-test.log`).
- Capability table row counts and evidence anchors: all 35 rows point at
  existing sections. Every result section has an evidence link.
- `python3 tools/audit_release_evidence.py` **fails** on a clean checkout:
  "release evidence differs". Cause: 6 extra files in
  `docs/assets/data/bridge-reference-20261216/` (2D/3D stress and solid
  JSON) and 3 modified reports (`benchmarks/bridge-topology-reference.md`,
  `benchmarks/l-bracket-optimized-peaks.md`,
  `benchmarks/l-bracket-optimized-refinement.md`) recorded in the manifest
  by an earlier revision. The manifest was never refreshed after the last
  edits. This is the "clean-room release gate open" row in the capability
  table, and the audit tool cannot currently pass.
- Evidence vs. text for `#bracket-coloring-replay`:
  `docs/assets/data/bracket-coloring-replay-20261223/summary.json`,
  `colored-repeat.json`, CSVs and optimization summaries match the report:
  2D 100 updates 2.53 s, 3D 40 updates 70.73 s, common→colored density gap
  0.002505, colored repeats byte-identical (gaps 0.0), uncolored 3D repeat
  not repeatable (0.003225), sampled peaks 31.61822/173.34017 within bounds.
  The report's numbers are accurate.
- Evidence vs. text for production portable scale:
  `production-portable-elasticity-scale-20261220/elasticity-3d-parity.json`
  8.25e−13, 20-update Serial 1042.74 s / CUDA 176.17 s; 512×256 elasticity
  Serial pilot projects to ~5927 s and the full pair is skipped. Heat scale:
  512×256 20-update objective gap 3.67e−11, raw design 1.05e−9, max true
  residual 4.98e−9, declared tolerance **5e−9** (case
  `heat-uniform-square-center-sink-512x256-matrix-free-20-update.json`), so
  the archived 1e−8-rounded gate is actually looser than the report's
  "100 s" typo-free "1e−10 protocol" only if you read the protocol, not the
  case; the archive matches.
- Production portable profiling: zeros of D2H in heat solve regions match
  JSON (`after/resident-profile-heat-2d.json`: solve d2h 0), but profiling
  is 2-update, small-mesh and stress/temperature still host.
- High-cost/default elasticity pilots: both pilot closures are 2D Serial
  548.64 s / 568.64 s (exceed 180 s projection gate → both full pairs
  skipped); 3D Serial 183.20–183.47 s also exceeds 180 s. If a future
  protocol raises the elapsed projection the 3D pairs are the cheapest
  missing Stage 5 evidence; 2D 512×256 elasticity has no eligible route yet
  (3,000-iteration CG cap, ~296 s first state).
- PLAN.md top checkpoint "Stage 5 stress bracket coloring": the replay is
  in 2D assembled direct and 3D portable CG-Jacobi but under a **fixed
  300 s cap**, "not convergence, feasibility of thresholded solids, or
  cross-platform determinism". The results page says exactly this, but the
  capability row "CUDA Kokkos design kernels ... CUDA stress replay exact with
  opt-in coloring" omits the 300 s / fixed-budget limit and the fact that
  coloring is default **off** and only tested on the two small brackets.
  Slight overstatement: the row reads as if CUDA stress replay is generally
  exact.
- `#bst` and `#eso` rows match archived reports. ESO: 80×40 stops at update
  30, update cap, not convergence — page says "bounded". Fine.
- `#q2-matrixfree` says "The FE state solve still runs on the CPU; this manual
  FEValues path is not the native deal.II MatrixFree SIMD implementation" —
  contradicts capability table "CG + Jacobi / SSOR / matrix-free: Assembled and
  portable matrix-free Q1/Q2" (no mention that Q2 matrix-free solves are host
  FEValues). A reader can read "portable Q2" as device-resident; the section
  text is the truth. Overstated.
- `#C3-normal-output` is the only result section with no asset/report link —
  its evidence lives in `docs/assets/data/c3-output-memory-final-*` only; low
  priority but the capability "CUDA design kernels" row links
  `#bracket-coloring-replay` only.
- Capability row "Benchmark manifests and reproducible archive: 16 manifests
  validated" — true, but `tools/audit_release_evidence.py` currently fails
  (see above), which is the stronger release-gate signal.
- Worktree: `git status` is clean except **untracked `results/`** — 85 MiB of
  large BESO runs (e.g. `results/beso-budget-controls-128x64/*`,
  `results/beso-solid-qualification`). `.gitignore` ignores `/build/` and
  pycache only; `results/` was never listed. These are experiment outputs from
  Dec 10 and are *not* referenced by any tracked report. Either ignore or
  delete before any clean-checkout gate; git status noise will otherwise mask
  real changes and blunt "clean worktree" provenance claims in manifests.
- PLAN.md "4.D.1 capability preflight" mentions "CPU heat SQP case under the
  CUDA build stops at 679 instead of 536 ... old CUDA build matches 679
  exactly" — this known cross-build variability is still an open SAND item
  and is not visible in docs/results.html; the capability row "SAND SQP
  verified bounded" does not mention the unresolved heat-SQP parity gap.
- PLAN.md top checkpoint lists "489 Python and 10 Serial / 16 CUDA-build
  focused CTests pass" for 4.D.5; last mention of full suite counts earlier
  is 488/486; results page repeats no test counts, fine.

## Highest-leverage next items (ranked)

1. **Make the release-evidence gate pass or document the failure.**
   Run `python3 tools/audit_release_evidence.py`; refresh
   `benchmarks/release-evidence-manifest.json` via `--write` only after
   confirming the 3 changed reports are the intended edits, and remove or
   record the 6 extra bridge-reference files. This is a 5-minute code/report
   fix that closes a concrete contradiction in the capability row
   "Benchmark manifests and reproducible archive ... clean-room release gate
   open" and is a precondition for any "release" claim.
2. **Fix the one broken results-page link** (`operator-test.log` →
   `portable-gmsh-cuda-test.log`, or add the missing log to the archive) and
   run a link audit over `docs/results.html`. Bounded, repeatable test:
   script that parses hrefs and asserts every `assets/...` target exists.
3. **Ignore or relocate `results/`** (`.gitignore` add `/results/`) and
   confirm `git status --short` is empty. Needed before Stage 5 "clean
   checkout" reproduction.
4. **No new scale run is justified under the current protocol.** The
   lowest-cost missing evidence is:
   - 512×256 2D elasticity production portable pair: Serial first-state CG
     cap 3,000 and ~296 s ⇒ ~5927 s projection (archived
     `portable-elasticity-energy-20261220`). Ineligible under the 3600 s
     gate; either raise the full-run budget explicitly (and record why) or
     accept a documented protocol-limited stop — do not burn a run.
   - 3D elasticity production pair `64×32×32` **is already archived**
     (`production-portable-elasticity-scale-20261220`, Serial 1042.74 s,
     CUDA 176.17 s, gap 8.24e−13).
   - high-cost 2D/3D elasticity full pairs: Serial pilots 568.64 s /
     183.47 s > the 180 s pilot×20 projection gate; 3D high-cost
     (64×32×32, ~183 s×20 ≈ 3660 s) is marginal and would cost ~1 h Serial.
   So stage 5 scale evidence cannot advance without a protocol decision;
   it is a reporting/decision item, not a run.
5. **Overstatement cleanup (reporting):** qualify the "CUDA Kokkos design
   kernels" row with the 300 s fixed-budget, default-off coloring and
   cross-platform caveat; qualify the Q2 "CG+Jacobi ... matrix-free" row to
   say Q2 matrix-free is host FEValues; add the unresolved SAND heat-SQP
   cross-build stop to the SAND row. One small commit on docs/results.html
   (and PLAN if needed). This is what "audit docs/results.html capability
   claims against archived evidence" most directly found.
6. **Conditional code item:** only if the Stage 5 exit gate requires
   stress-bracket *convergence or realization*, the next code step is a
   threshold-realized solid for the colored 3D bracket (which currently has
   no feasibility claim) — but the report explicitly disclaims it and the
   earlier sharp-solid screen showed solid peaks far above the density
   bounds; that is a research task, not a next checkpoint.

## Recommended next step

**Reporting + gate repair, not a scale run and not code.** Specifically, in
order:

1. Fix the release-evidence manifest/gate (item 1) and broken link (item 2).
2. Add `results/` to `.gitignore` (item 3) so `git status` is clean.
3. Qualify the three overstated capability rows (item 5).
4. Only then pick a scale experiment: the only Stage 5 pair not already
   archived under the capped protocol is high-cost 2D/3D elasticity and
   512×256 2D elasticity; both fail the current 3600 s projection gate, so
   record them as **protocol-limited stops** and move to reporting/release,
   unless the user explicitly authorizes raising the full-run budget.

## Commands

```sh
# 1. Release evidence gate (currently fails)
python3 tools/audit_release_evidence.py
# inspect the 3 changed reports and 6 extra bridge files, then if intended:
python3 tools/audit_release_evidence.py --write
# re-run must print a file count and exit 0

# 2. Results-page link audit (write once, run always)
python3 - <<'EOF'
import re, os
h = open('docs/results.html').read()
missing = [x for x in set(re.findall(r'href="(assets/[^"]+)"', h))
           if not os.path.exists(os.path.join('docs', x))]
assert not missing, missing
print('ok: all asset links resolve')
EOF

# 3. Worktree hygiene
echo '/results/' >> .gitignore   # only results/ is untracked; confirm
git status --short

# 4. Optional verification that coloring replay reproduces in a fresh dir
./build/reference-venv/bin/python benchmarks/replay_mma_brackets.py \
  /tmp/plan-next-colored cuda
# then compare with the archived colored dir (permuted CSV gaps only)
```

## Acceptance criteria

- `python3 tools/audit_release_evidence.py` exits 0 (manifest matches the
  checked-in reports and archives).
- Every `assets/...` href in `docs/results.html` resolves; 165 cards ↔ 165
  sections; chip counts equal cards; no duplicate `id=`.
- `git status --short` is empty on a clean checkout (no `results/`).
- Capability table: the CUDA-stress, Q2-matrix-free and SAND-SQP rows carry
  the limits found above (300 s/fixed-budget/default-off; host Q2 FEValues;
  cross-build heat-SQP stop).
- If a new scale run is authorized: pilot ≤ 600 s, pilot×20 ≤ 3600 s,
  true residual ≤ case tolerance (note 5e−9 for the 512×256 heat case),
  host RSS ≤ 4 GiB, device ≤ 6 GiB, objective gap ≤ 1e−4 relative, and
  all 21 states recorded with executable/source SHA-256.

## Dead ends / cautions

- Do **not** start a fresh 512×256 elasticity pilot: the archived 3,000-CG
  first state is ~296 s Serial → ~5927 s for 20 updates, beyond the 3600 s
  gate; repeating it burns ~5–10 min and cannot change feasibility.
- Do **not** treat `results/` as reproducible evidence: it is untracked and
  unreferenced by tracked reports; the archived copies under
  `docs/assets/data/` are the citable ones.
- The one seemingly broken asset (`operator-test.log`) is a naming mismatch,
  not a missing experiment; do not regenerate the archive just for this.
