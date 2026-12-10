# Connected BESO 64×32 comparison

## Result

The classic and connected BESO variants were run from the same fully solid 64×32 2D elasticity cantilever for 80 updates. Both used the centered 20% end load, density-weighted one-field sensitivity filter with radius 0.15, 40% target volume, 2% BESO evolutionary-rate cap, linear SIMP, and a direct CPU solve. Both reached the same binary volume (819/2,048 cells, 0.399902).

| Variant | Initial compliance | Final compliance | Four-neighbor components | Largest component | Components ≤10 cells |
| --- | ---: | ---: | ---: | ---: | ---: |
| Classic BESO | 1.23746 | 3.02002 | 5 | 814 cells (99.39%) | 4 (5 cells) |
| Connected BESO | 1.23746 | 2.98375 | 1 | 819 cells (100%) | 0 |

The connected version gives a modest 1.2% lower compliance in this run and preserves one four-neighbor material component. It improves this small matched example, but does not qualify BESO generally or establish convergence. The large 512×256 classic BESO result remains poor and unchanged; test the connected variant at larger resolution before judging its usefulness there.

![Classic and connected BESO density fields at the same 64×32 grid and 40% volume](../docs/assets/data/beso-connected-64x32/classic-vs-connected.png)

## Implementation and checks

`BESO_CONNECTED` is a separate optimizer choice. Each accepted deletion is checked for connectivity and required attachment retention; additions come from the connected frontier. The update honors the classic BESO per-update flip budget and keeps the target cell count. A focused C++ test checks binary state, exact volume progression, attachments, connectivity, and dimension validation.

- Serial unit test: passed (`beso_connected_serial`).
- CUDA unit test: passed (`beso_connected_cuda`).
- Python case capability tests: 93 passed.
- The end-to-end comparison used CPU Serial with `SparseDirectUMFPACK`; the CUDA test covers the optimizer update kernel path, not a CUDA finite-element solve.

## Reproduction

Use [`cases/beso-connected-cantilever-2d.json`](../cases/beso-connected-cantilever-2d.json) and change `optimizer` to `BESO` for the matched classic run. The archived case resolves to the settings recorded in [`resolved.json`](../docs/assets/data/beso-connected-64x32/resolved.json). Both final fields, histories, and summaries are in [`docs/assets/data/beso-connected-64x32/`](../docs/assets/data/beso-connected-64x32/).

The matched connected/classic 512×256 screen now passes the fixed-budget topology, volume, attachment, and residual gates with one component and no tiny islands. Keep the connected variant experimental until convergence and broader problem/dimension checks pass; see [the large-grid report](beso-connected-512x256.md).
