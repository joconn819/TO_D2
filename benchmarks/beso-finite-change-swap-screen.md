# Connected BESO finite-change swap screen

## Question

Connected BESO ranks binary cell changes with a filtered continuous sensitivity score. This screen checks how well that local model predicts the actual compliance change of a whole-cell add/remove swap. Finite-variation sensitivity analysis is motivated by work on discrete topology optimization, where first-order continuous interpolation can misestimate finite changes; this screen itself uses direct finite-element reanalysis as the reference, not the published FVSA/CGM estimator ([Cunha et al., 2021](https://arxiv.org/abs/2104.04571)).

## Setup

The case is a 64×32 plane-strain cantilever with 2,048 design cells and 4,290 analysis DOFs, a centered 20%-height right-face traction, a fixed left clamp, 40% target volume, linear SIMP (p=1), one-field sensitivity filtering with radius 0.15 m, and connected BESO. The run uses assembled CGSSOR with requested relative tolerance 1e-8, an 80-update cap, one thread, and an 8 GiB process virtual-memory cap.

At the first exact-volume design (optimization history iteration 31), the optimizer exposed eight distinct legal single-cell swaps. Each direct candidate solve used the same mesh, load, material law, stiffness floor, solver, and FE model as the current design. The first-order estimate is the raw compliance gradient difference `g_add − g_remove`; the filtered ranking gain is the score used to prioritize the swap. Cell IDs are zero-based. The probe ran once and did not modify the normal BESO update.

## Candidate results

| Add cell | Remove cell | Filtered ranking gain | First-order Δ compliance | Direct Δ compliance |
|---:|---:|---:|---:|---:|
| 626 | 1761 | 9158.44 | −0.335615 | −0.056594 |
| 1458 | 289 | 9152.55 | −0.335626 | −0.056606 |
| 560 | 1496 | 8544.08 | −0.298208 | −0.054168 |
| 1520 | 536 | 8541.82 | −0.298240 | −0.054178 |
| 625 | 1681 | 8207.35 | −0.300894 | −0.000935 |
| 1457 | 337 | 8203.42 | −0.300833 | −0.001003 |
| 691 | 335 | 7699.06 | −0.144833 | −0.002354 |
| 1395 | 1618 | 7691.87 | −0.145934 | −0.005371 |

All eight estimates predict improvement, and all eight direct solves confirm the sign. The magnitude does not match: first-order estimates range from −0.145 to −0.336, while direct changes range from −0.00094 to −0.0566. The median absolute-magnitude ratio is 16.6. Across these eight candidates, Spearman rank correlation is 0.405 between raw first-order Δ compliance and direct Δ compliance, and 0.714 between filtered ranking gain and direct improvement. The sample is small and comes from one state; it is not evidence of general ranking accuracy or a topology-quality pass.

## Trajectory and backend checks

The diagnostic CPU run has the same final compliance as the no-probe reference (2.854612679800027), the same best visited update (44), and an identical optimization history CSV. This confirms that candidate enumeration and reanalysis did not alter the normal optimizer path. The CPU realized STL is byte-identical to the no-probe reference STL; its 819-cell solid reanalysis compliance is 2.8697187154 with relative free residual 4.94e-10. The CUDA realized STL is also byte-identical, and CPU/CUDA solid compliance differs by 4.6e-14. The BESO shape remains the same unqualified topology.

The CUDA run selected the same eight cell pairs. CPU/CUDA final compliance differs by 2.66e-14, the maximum compliance-history difference is 1.20e-12, volumes and design changes match, and the largest direct candidate-change difference is 2.47e-12. Peak RSS was 67,660 KiB for CPU Serial and 290,740 KiB for CUDA; total run times were 3.54 s and 3.96 s respectively.

## CGM-style diagnostic estimate

A follow-up pilot uses a 40-iteration warm-started Jacobi-PCG solve on each candidate stiffness system. Its initial displacement is the current design state, and its compliance-change estimate is `f·(u_40 − u_current)`, consistent with this codebase's `f·u` response convention. The full candidate direct solve remains the reference. This is a CGM-style truncated candidate-state estimate, not a reproduction of the published method.

| Add cell | Remove cell | Truncated CG estimate | Direct Δ compliance | Relative residual |
|---:|---:|---:|---:|---:|
| 626 | 1761 | −0.006948 | −0.056594 | 0.08933 |
| 1458 | 289 | −0.006948 | −0.056606 | 0.08934 |
| 560 | 1496 | −0.006920 | −0.054168 | 0.09337 |
| 1520 | 536 | −0.006923 | −0.054178 | 0.09352 |
| 625 | 1681 | +0.000316 | −0.000935 | 0.00735 |
| 1457 | 337 | +0.000311 | −0.001003 | 0.00689 |
| 691 | 335 | −0.000208 | −0.002354 | 0.01390 |
| 1395 | 1618 | −0.000214 | −0.005371 | 0.01367 |

Across these eight candidates, the truncated estimate has Spearman rank correlation 1.0 and mean absolute error 0.02546 against direct changes, versus 0.405 and 0.24112 for raw first order. Its median absolute-magnitude ratio is 0.125, so it strongly underestimates most changes, and it predicts the wrong sign for the two smallest direct improvements. Relative residuals range from 0.00689 to 0.09352. Treat these results as a diagnostic on one state, not evidence of held-out estimator accuracy.

The probe is observational only: the final compliance remains 2.854612679800027 and the optimization history matches the no-probe reference within 1e-9 relative and 1e-11 absolute per response. CPU and CUDA select the same cell pairs, match candidate estimates within 1.43e-14 and direct changes within 2.47e-12, and produce byte-identical realized STLs. The CUDA backend accelerates design kernels only; PDE solves remain host-side. This experiment does not change BESO ranking.

## Conclusion and next step

Keep the density-weighted sensitivity filter as the preferred BESO reference: the matched filter-choice study found the unfiltered field visibly more irregular, with worse realized compliance and perimeter metrics. The filtered design still needs broader qualification, but the evidence does not support dropping its filter. The truncated CG estimate improves ranking on this small sample while remaining materially underconverged. The follow-on [multi-state validation](beso-cgm-multistate-validation.md) sampled four held-out states. The 40-step estimate has 56.25% sign accuracy and negative mean within-state rank correlation; a 160-step follow-up lowers residuals but does not improve held-out ranking. Neither estimate may guide optimizer moves. The assembled-Q1 Woodbury implementation now matches direct reanalysis on five states and 40 legal swaps; see the [held-out multi-state report](beso-woodbury-multistate.md). Preserve the density-weighted filter and existing exact-volume, attachment, connectivity, manifold, and realized-solid gates. Keep BESO experimental until equal-volume realized response and member-width behavior improve on matched 2D cases.

Inputs and raw outputs: [case](../docs/assets/data/beso-finite-change-swap-screen/case.json), [metrics](../docs/assets/data/beso-finite-change-swap-screen/metrics.json), [CPU archive](../docs/assets/data/beso-finite-change-swap-screen/cpu/), and [CUDA archive](../docs/assets/data/beso-finite-change-swap-screen/cuda/).
