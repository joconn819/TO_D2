# Exact finite-variation BESO swap check with Woodbury updates

## Scope and decision

The density-weighted filter remains the selected BESO reference. This experiment does not change the filter, BESO score, or optimizer moves. It replaces the previous small-system algebra-only demonstration with an assembled Q1 finite-element implementation for the frozen 64×32 cantilever diagnostic, and checks its finite compliance changes against the existing full candidate reanalysis.

Five exact-volume states were sampled: update 31 for development, then updates 41, 51, 61, and 71 as held-out states. Eight legal add/remove swaps were evaluated at each state. The estimator is diagnostic only. Its evidence covers one single-load 2D Q1 cantilever and must not be generalized to other geometries, dimensions, element orders, or response types.

## Method

At each sampled state, the code retains the assembled constrained system matrix and Q1 element stiffness matrices. It factors the current stiffness matrix once, then solves for inverse-action columns associated with the free DoFs of each proposed add/remove pair. For the local signed stiffness change \(K'=K+R^T D R\), with \(A=R K^{-1}R^T\), current local displacement \(q=Ru\), and fixed load \(f\), it evaluates

\[
\Delta(f^T K^{-1}f)=-q^T(I+DA)^{-1}Dq.
\]

This is the Woodbury finite-change identity for the actual local FE stiffness perturbation. Clamped DoFs are removed from the local update. The configured binary material stiffness difference includes the void stiffness floor. The direct candidate solve remains the comparison oracle. The calculation runs after the normal optimizer update has selected its swaps, so the estimate cannot affect the trajectory.

## Held-out accuracy

| State | Candidate swaps | Sign accuracy | Spearman rank | Mean absolute error | Maximum absolute error | Top-1 regret |
|---:|---:|---:|---:|---:|---:|---:|
| 41 | 8 | 100% | 1.000 | 4.86e−12 | 1.25e−11 | 0 |
| 51 | 8 | 100% | 1.000 | 5.33e−12 | 1.85e−11 | 0 |
| 61 | 8 | 100% | 1.000 | 5.69e−12 | 1.69e−11 | 0 |
| 71 | 8 | 100% | 1.000 | 2.30e−12 | 4.98e−12 | 0 |

Across the 32 held-out swaps, sign accuracy is 100%, mean within-state Spearman correlation is 1.000, mean absolute error is 4.54e−12, maximum absolute error is 1.85e−11, and mean top-candidate regret is zero. Development state 31 also has exact rank agreement and a 1.40e−11 maximum absolute error. These results validate the Woodbury implementation against the direct reanalysis for this frozen problem; they do not establish BESO topology quality.

## Cost and CPU/CUDA-design parity

| Backend selection | Five-state Woodbury factorizations | Woodbury local updates | Direct candidate reanalysis | Whole run wall | Peak host RSS |
|---|---:|---:|---:|---:|---:|
| CPU Serial | 0.066 s | 0.656 s | 1.512 s | 6.45 s | 78,692 KiB |
| CUDA Kokkos design backend | 0.065 s | 0.639 s | 1.522 s | 7.12 s | 296,220 KiB |

The Woodbury candidate calculation includes one current-system factorization for each of five states; its summed factorization plus local-update time is 0.722 s on CPU, compared with 1.512 s for the 40 direct candidate reanalyses. This comparison excludes shared optimizer work and is specific to this mesh and solver stack. The 8 GiB virtual-memory cap and one-thread setting were used. CPU/CUDA-selected runs choose identical swaps and preserve byte-identical STL output; maximum CPU/CUDA Woodbury difference is 2.43e−13 and final objective difference is 2.67e−14. The deal.II finite-element assembly and PDE solves remain host-side; the CUDA backend selects Kokkos design operations. Host RSS does not include GPU device allocations.

The candidate diagnostic adds output fields but leaves optimization history, final compliance (2.854612679800027), and realized STL unchanged relative to the existing diagnostic reference. The density-weighted filter remains in use and selected. The result does not fix the visibly poor classic BESO topology.

## Reproduction and archive

Run the frozen case on both backend selections with one thread and an 8 GiB cap:

```sh
ulimit -v 8388608
OMP_NUM_THREADS=1 python3 tools/topd2.py run cases/beso-swap-reanalysis-64x32-80.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir build/repo-serial/case-runs/beso-woodbury-64x32
OMP_NUM_THREADS=1 python3 tools/topd2.py run cases/beso-swap-reanalysis-64x32-80.json \
  --executable build/repo-cuda-host/topd2 --backend cuda \
  --output-dir build/repo-cuda-host/case-runs/beso-woodbury-64x32
python3 tests/check_beso_cgm_diagnostic.py \
  build/repo-serial/case-runs/beso-woodbury-64x32/beso-swap-reanalysis-64x32-80 \
  build/repo-cuda-host/case-runs/beso-woodbury-64x32/beso-swap-reanalysis-64x32-80
```

Regenerate the summary with `benchmarks/summarize_beso_woodbury.py`. The run JSON, histories, solver traces, final field, STL, resource records, and summary are archived in [`docs/assets/data/beso-woodbury-64x32/`](../docs/assets/data/beso-woodbury-64x32/).

## Limits and next work

The implementation currently requires assembled Q1 elasticity and the existing diagnostic's single-load 2D cantilever contract. The local reduced matrix solve is dense and small, but doing the global inverse actions may become costly as the mesh and candidate count grow. Benchmark reuse, factorization cost, and estimator error at larger grids before changing BESO ranking. Keep the filtered BESO field selected and retain direct reanalysis as the oracle until broader held-out cases and equal-volume realized-solid quality gates pass.
