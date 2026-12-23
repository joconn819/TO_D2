# plan-next report

Artifact: `.swarm/plan-next.md` (details, commands, acceptance criteria).
Worktree unchanged (only `.swarm/plan-next.md` added).

**Method.** Cross-checked PLAN.md top checkpoints, docs/results.html
(capability table + 165-card grouped index), and archived JSON/CSV under
`docs/assets/data/` for Stage 5; ran the release-evidence audit and a full
asset-link scan.

**Findings.**
- results.html reorg is internally consistent: 165 cards ↔ 165 result
  sections, chip counts match, no duplicate ids, 835/836 asset links resolve.
  One broken link: `portable-gmsh-elasticity-20261220/cuda/operator-test.log`
  (CUDA dir has `portable-gmsh-cuda-test.log`).
- `python3 tools/audit_release_evidence.py` **fails** on a clean checkout:
  3 modified reports and 6 extra `bridge-reference-20261216` files vs the
  stale manifest. This directly contradicts the "reproducible archive"
  capability row and blocks a clean-room gate.
- `git status` is clean except untracked `results/` (85 MiB of Dec-10 BESO
  runs, unreferenced by reports; `/results/` is not in `.gitignore`).
- Coloring replay numbers match archive exactly (2.53 s / 70.73 s, 0.002505
  cross-mode, 0.003225 uncolored non-repeat, byte-identical colored repeat).
- Scale archives verified: 3D elasticity 64×32×32 20-update pair archived;
  512×256 elasticity pilot projects ~5927 s (>3600 s gate); high-cost
  elasticity Serial pilots 568.64/183.47 s exceed the 180 s pilot×20 gate.
  No eligible new Stage 5 run exists without a protocol change.
- Overstated capability rows: CUDA-kernels row implies general exact stress
  replay (only 2 small fixed-budget brackets with default-off coloring,
  300 s cap); Q2 matrix-free row implies portable/device execution (host
  FEValues); SAND row omits known cross-build heat-SQP stop (679 vs 536).
- PLAN's "489 Python / 10 Serial / 16 CUDA CTests" not repeated on the page
  (fine).

**Recommended next step: reporting + gate repair, not code or a scale run.**
1. Refresh/repair release-evidence manifest so `audit_release_evidence.py`
   exits 0 (inspect 3 report edits + 6 bridge files first).
2. Fix the broken asset link and add a repeatable link-audit check.
3. Ignore/relocate `results/`; confirm empty `git status`.
4. Qualify the three capability rows.
5. Record 512×256 elasticity and high-cost elasticity as protocol-limited
   stops unless the user authorizes raising the 3600 s full-run budget.

**Dead ends.** Starting a 512×256 elasticity pilot (cannot pass projection
gate), treating untracked `results/` as evidence, regenerating the Gmsh
archive for a filename mismatch.

**Open gap:** whether the user wants the 3600 s gate raised to attempt the
high-cost elasticity full pairs — that is the only remaining unpaid Stage 5
run, and it requires an explicit budget decision.
