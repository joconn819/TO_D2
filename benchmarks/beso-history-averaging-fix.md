# BESO sensitivity-history averaging correction

## Change

The BESO update recursively averaged the current filtered sensitivity with the preceding *already averaged* score. That behaves like an exponential moving average and gives older sensitivities more weight than the standard two-iteration history average. The update now stores the previous raw filtered sensitivity and averages only that value with the current one. Huang and Xie’s BESO formulation describes this two-step history average and a separate evolutionary volume trajectory; the repository has corrected the former here, while the latter remains a distinct roadmap item. See [Huang and Xie (2007)](https://www.sciencedirect.com/science/article/pii/S0168874X07000777) and the later open-access summary of the same equations in [Yin et al. (2019), equations 7–9](https://hub.hku.hk/bitstream/10722/274893/1/Content.pdf?accept=1#page=3).

## CPU results

Both runs use CPU Serial, one thread, density-weighted one-field sensitivity filtering, linear SIMP, and an 8 GiB per-process virtual-address-space cap. They ran sequentially. The 128×64 comparison repeats the 400-update connected-BESO case with a decaying rate and one-swap late phase.

| Grid | History method | Updates | Compliance | Volume | Components | Tiny-island cells | Perimeter / solid cell | Final design change | Peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 64×32 | Recursive average (archived) | 120 | 3.32440 | 0.399902 | 1 | 0 | 0.58608 | 0.01855 | Not archived |
| 64×32 | Current + previous raw sensitivity | 120 | 3.08403 | 0.399902 | 1 | 0 | 0.42735 | 0.01855 | 65.6 MiB |
| 128×64 | Recursive average (archived) | 400 | 2.40482 | 0.399902 | 1 | 0 | 0.30403 | 0.000244 | Not archived; see [rate-decay report](beso-rate-decay-screen.md) |
| 128×64 | Current + previous raw sensitivity | 400 | 2.56581 | 0.399902 | 1 | 0 | 0.30647 | 0.000244 | 76.1 MiB |

The small grid has lower compliance and a 27.1% lower perimeter measure after the correction. At 128×64, compliance is 6.7% higher and perimeter is 0.8% higher. Both results preserve one connected component, exact rounded volume, and no tiny islands; the 128×64 corrected run’s maximum recomputed residual is 9.99e-9. Its final design still changes by one add/remove pair, so the stability window does not trigger. This is mixed evidence, not a topology-quality pass.

The final-20 compliance range on the 128×64 corrected run is 0.067% of its mean, compared with 0.051% in the archived run. Correcting the temporal average therefore does not explain or resolve the poor-looking members. Connectivity and low perimeter metrics also do not establish useful member widths or a good realized solid.

![Matched BESO density fields before and after correcting the sensitivity history average](../docs/assets/data/beso-history-average/comparison.svg)

## Verification and next step

The new formula has a focused regression check for the initial value and two consecutive exact pair averages. `build/tests-serial/beso serial` passes, and `build/test-cuda-shared/beso cuda` passes on the RTX 4060 Laptop GPU. The CPU model runs use 64×32 and 128×64 and stayed below 80 MiB peak RSS.

Keep BESO marked experimental and unqualified. Next separate target-volume evolution from the swap budget, expose the maximum addition ratio independently, and compare the standard spatial sensitivity average with the current density-weighted option on a matched connected case. Freeze member-width and independent solid-reanalysis gates before any further scale run.

The [64×32 archive](../docs/assets/data/beso-history-average/64x32/) and [128×64 archive](../docs/assets/data/beso-history-average/128x64/) each include the input, resolved case, history, linear-solve residuals, timing, GNU time output, density VTU, topology metrics, and preview.
