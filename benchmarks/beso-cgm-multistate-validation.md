# Multi-state BESO finite-change estimate validation

## Question and decision

The 40-iteration warm-started Jacobi-PCG candidate-state estimate improved ranking on one sampled state, but that evidence was too narrow to change BESO move selection. This validation samples five exact-volume states on the same 64×32 case and compares the truncated estimate with full direct candidate reanalysis. The density-weighted sensitivity filter and regular BESO updates remain unchanged.

The estimate does **not** pass the held-out ranking check. Keep it diagnostic-only and do not use it to guide BESO swaps. Increasing the iteration cap from 40 to 160 reduces residuals, but does not improve held-out sign accuracy or top-candidate choice. The selected density-weighted filter remains the visually coherent reference; this diagnostic gives no reason to remove it.

## Setup

The case is the connected-BESO 64×32 plane-strain cantilever: 2,048 design cells, 4,290 analysis DoFs, 40% target volume, one-field density-weighted sensitivity filter of radius 0.15 m, linear SIMP, fixed left clamp, and centered 20%-height right-face traction. The run has an 80-update cap, one thread, and an 8 GiB per-process limit. Eight legal add/remove swaps are sampled at each exact-volume state, with a ten-update spacing.

Iteration 31 is treated as the development state because the 40-step setting was first inspected there. Iterations 41, 51, 61, and 71 are held out from that choice. No estimate is used by the optimizer. Each candidate gets both the warm-started truncated CG solve and a full direct candidate reanalysis. The 160-step follow-up is CPU-only and uses the same states and candidate swaps.

## Held-out results

| CG iteration cap | Held-out sign accuracy | Mean within-state Spearman | Mean absolute error | Mean top-1 regret | Maximum CG residual |
|---:|---:|---:|---:|---:|---:|
| 40 | 56.25% | −0.202 | 0.006177 | 0.013562 | 0.1104 |
| 160 | 43.75% | 0.042 | 0.006466 | 0.013148 | 0.0196 |

The first-order compliance difference is also reported as a comparison. On these same held-out candidates it gets 84.38% of improvement signs correct and has mean top-1 regret 0.002609, although its mean absolute error is larger (0.046006). That comparison does not qualify first order as a general search rule; it shows that the current truncated solve estimate does not add reliable ranking information here.

At 40 iterations, per-state CG estimate results are:

| Iteration | Sign accuracy | Spearman | Mean absolute error | Top-1 regret | Maximum residual |
|---:|---:|---:|---:|---:|---:|
| 31 · development | 75.00% | 1.000 | 0.025459 | 0.000000 | 0.09352 |
| 41 · held out | 62.50% | −0.333 | 0.003301 | 0.002276 | 0.03028 |
| 51 · held out | 37.50% | −0.095 | 0.013324 | 0.031779 | 0.11038 |
| 61 · held out | 50.00% | −0.595 | 0.005046 | 0.019708 | 0.07359 |
| 71 · held out | 75.00% | 0.214 | 0.003038 | 0.000485 | 0.03869 |

The 160-step cap lowers the largest held-out residual from 0.1104 to 0.0196, but the selected candidate still has average regret 0.013148. The 61-state estimate selects a swap whose direct change is positive (+0.009426), while another sampled swap improves compliance by 0.010282. Convergence alone is not enough to accept this ranking estimator.

## Trajectory and backend checks

The 40-step five-state CPU run finishes at compliance 2.854612679800027, equal to the pre-probe reference within the archived numerical tolerance; its full optimization history and realized STL match the reference. CPU and CUDA-design runs sample the same state/candidate pairs, produce byte-identical STLs, and have final compliance difference 2.65e-14. The largest CPU/CUDA candidate estimate difference is 8.66e-10; direct candidate changes differ by at most 2.47e-12. The FE solves remain host-side; CUDA covers portable design kernels.

Focused Serial checks pass for five-state sampling and trajectory preservation. The CUDA-enabled CTest group passes all five checks: Serial run/output, CUDA run, history parity, and candidate parity. The 160-step CPU-only checker also confirms five states, eight candidates per state, unchanged trajectory, and the reference STL.

## Reproduction and archive

Run the 40-step CPU/CUDA case and 160-step CPU follow-up from the repository root:

```sh
python3 tools/topd2.py run cases/beso-swap-reanalysis-64x32-80.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir build/repo-serial/case-runs/beso-cgm-64x32-serial
python3 tools/topd2.py run cases/beso-swap-reanalysis-64x32-80.json \
  --executable build/repo-cuda-host/topd2 --backend cuda \
  --output-dir build/repo-cuda-host/case-runs/beso-cgm-64x32-cuda
python3 tools/topd2.py run cases/beso-cgm-multistate-160-64x32-80.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir build/repo-serial/case-runs/beso-cgm-multistate-160-serial
```

Use one thread and the repository's `tests/run_with_memory_limit.py --memory-mib 8192 --` wrapper when reproducing. `tests/check_beso_cgm_diagnostic.py` checks the no-probe trajectory and CPU/CUDA candidate agreement. `benchmarks/summarize_beso_cgm_multistate.py` regenerates the summary metrics from the archived JSON. Raw run records, cases, summaries, and the canonical byte-identical STL are in [`docs/assets/data/beso-cgm-multistate-64x32/`](../docs/assets/data/beso-cgm-multistate-64x32/).

## Limits and next step

This is one benchmark and one optimization trajectory. It rejects the current 40/160-step warm-started candidate-state solve as a reliable held-out ranking score; it does not reject the density-weighted filter or establish a better BESO move rule. The subsequent [assembled-Q1 Woodbury finite-variation diagnostic](beso-woodbury-multistate.md) now matches this same direct-reanalysis oracle across five states; the four held-out states have perfect sign and rank agreement at this mesh. It remains diagnostic-only and does not guide optimizer ranking. Keep the density-weighted filtered BESO field as the selected visual reference; expand validation across meshes and problem variants, then evaluate equal-volume realized-solid quality before considering estimator-guided moves.
