# Connected BESO 512×256 screen

## Result

A 35-update `BESO_CONNECTED` run was compared with the archived 35-update classic BESO case on the same 512×256 single-load elasticity cantilever. Both use density-weighted one-field sensitivity filtering, physical filter radius 0.01875 (4.8 cell widths), 40% target volume, linear SIMP, centered 20% end load, and CGSSOR with relative tolerance 5e-9 and a 6,000-iteration cap. Both were run on CPU Serial with on-the-fly filter storage.

| Variant | Updates | Volume | Compliance | Four-neighbor components | Largest component | Tiny components (≤10 cells) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Classic BESO | 35 | 0.399994 | 2.767762 | 313 | 52,057 cells (99.29%) | 312 (371 cells) |
| Connected BESO | 35 | 0.399994 | 2.772111 | 1 | 52,428 cells (100%) | 0 |

The connected screen eliminates all disconnected solids and tiny islands at the same discrete target volume. Its compliance is 0.16% higher than classic BESO. It retains all 256 clamp cells and all 52 centered-load cells. The largest recomputed true residual is 5.01e-9, below the 1e-8 acceptance threshold. The run stopped at its fixed 35-update budget, so convergence is not established.

![Matched classic and connected BESO fields at 512 by 256 resolution](../docs/assets/data/beso-connected-512x256/classic-vs-connected.png)

## Cost and limits

The connected run took 732.84 seconds wall time and peaked at 250,908 KiB RSS under an 8 GiB virtual-memory cap. Its timing report attributes 189.15 seconds to optimizer updates. A single timing run is not enough to claim a runtime improvement; the classic archive reports 734.18 seconds, but system load varied and the connected update does additional work. The connected optimizer test passes on Serial and CUDA, while this large end-to-end solve was CPU Serial (deal.II state and adjoint solves remain CPU-side).

This passes the large-grid connectivity, volume, attachment, and residual screen. It does not establish optimizer convergence, prove quality on 3D, or address the separate classic BESO fields already archived at 80 updates. Keep `BESO_CONNECTED` experimental and retain classic BESO as a distinct selectable method.

## Reproduction and artifacts

Run [`cases/beso-connected-large-512x256-35-update.json`](../cases/beso-connected-large-512x256-35-update.json) with the repository case runner and built executable. The exact resolved settings, binary density VTU, history, true-residual trace, timing report, topology metrics, and preview are archived in [`docs/assets/data/beso-connected-512x256/`](../docs/assets/data/beso-connected-512x256/). The matched classic data are linked from the large-screen report and its existing archive.
