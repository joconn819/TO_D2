# BESO rate-decay screen

This follow-up tests whether reducing the BESO flip budget improves the rough fixed-rate fields. All three runs use the same CPU Serial 128×64 connected cantilever as the small-grid quality screen: a 40% volume target, centered 20% load patch, one-field sensitivity filter with radius 4.8 cells, on-the-fly filter storage, assembled CGSSOR, and linear SIMP p=1. Each app process ran sequentially under an 8 GiB virtual-address-space cap. The initial discrete rate is 2% per update; the configured `move_limit=0.2` does not raise that cap.

| Updates | Rate decay | Final compliance | Final change | Components | Tiny-island cells | Perimeter/solid | Stop |
|---:|---|---:|---:|---:|---:|---:|---|
| 120 | 2% → 0.5% over 100 updates | 2.41732 | 0.00464 | 1 | 0 | 0.31685 | iteration limit |
| 240 | 2% → 0.5% over 200 updates | 2.44441 | 0.00488 | 1 | 0 | 0.30037 | iteration limit |
| 300 | 2% → 0.1% over 120 updates | 2.41840 | 0.00098 | 1 | 0 | 0.30220 | iteration limit |

Every run reached the same rounded binary volume, 0.399902. The 300-update design has one four-neighbor component and no tiny islands. Its exposed-edge perimeter per solid cell is 23.4% lower than the previous 120-update connected screen (0.39438), while compliance is 4.6% lower (2.53385 to 2.41840). These are matched-method comparisons, but they do not qualify the topology: the design is still changing after 300 updates, and the longer 240-update trajectory has higher final compliance than the 120-update trajectory. Slower evolution makes the member boundaries less jagged, but objective oscillation and convergence remain unresolved.

The new case controls are optional. `beso_rate_decay_iterations=0` preserves the previous fixed rate; otherwise the rate falls linearly from `min(move_limit, 0.02)` to `beso_final_evolutionary_rate` across the requested updates. `beso_stability_window=0` disables early stopping; a positive value stops only after that many consecutive unchanged updates at the exact rounded target volume. A 16×8 CPU smoke case exercised the stop and ended at update 52 with stop reason `beso_stability_window`, volume 0.398438, and a five-update unchanged window. Its coarse-grid compliance is only a control-flow check, not a quality result.

The requested eight-update stability window did not trigger in any 128×64 run. Do not label the displayed fields converged or successful. Next investigate objective oscillation and compare matched threshold-realized OC/MMA designs by solid reanalysis, member width, and volume before scaling this schedule to larger grids.

![Connected BESO density after 300 updates with a decayed final rate](../docs/assets/data/beso-rate-decay/128x64/300-updates/preview.png)

Artifacts and previews for all three runs are in [`docs/assets/data/beso-rate-decay/128x64/`](../docs/assets/data/beso-rate-decay/128x64/). Reproduce with the included case JSON files and `python3 tools/topd2.py run CASE --executable build/repo-serial/topd2 --no-realization`.

## One-swap late-phase experiment

After the 300-update result remained rough and kept changing, a bounded CPU Serial follow-up used the same 128×64 geometry, load patch, filter, target volume, and solver. The rate decayed from 2% to 0.01% over 160 updates; at the final rate, the discrete budget permits at most one add/remove swap per update. The case allowed 400 updates and requested an eight-update no-change window. It used one thread, on-the-fly filter storage, and an 8 GiB virtual-memory cap.

| Updates | Final compliance | Volume | Components | Tiny-island cells | Perimeter/solid | Last change | Stop |
|---:|---:|---:|---:|---:|---:|---:|---|
| 300-update reference | 2.41840 | 0.399902 | 1 | 0 | 0.30220 | 0.00098 | iteration limit |
| 400-update one-swap phase | 2.40482 | 0.399902 | 1 | 0 | 0.30403 | 0.00024 | iteration limit |

The one-swap schedule lowers compliance by 0.56% relative to the 300-update reference, while perimeter/solid is essentially unchanged (0.6% higher). It still changes two cells per update and misses the stability window. This is not a usable or converged topology; reducing the move budget alone does not fix the poor-looking BESO members. The method needs a better update/convergence strategy and comparison by independent solid reanalysis before being presented as a successful result.

![Connected BESO after a 400-update one-swap late phase](../docs/assets/data/beso-rate-decay/128x64/400-one-swap/preview.png)

The new case and full history, residuals, timing, summary, density VTU, preview, and topology metrics are archived in [`docs/assets/data/beso-rate-decay/128x64/400-one-swap/`](../docs/assets/data/beso-rate-decay/128x64/400-one-swap/). Reproduce it with [`cases/beso-quality-128x64-connected-one-swap-final.json`](../cases/beso-quality-128x64-connected-one-swap-final.json).
