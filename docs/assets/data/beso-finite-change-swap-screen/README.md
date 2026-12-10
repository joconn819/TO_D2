# Connected BESO finite-change swap screen

A one-time diagnostic at the first exact-volume state (iteration 31) compared eight sensitivity-ranked, connected add/remove pairs using the same linear-elasticity analysis. The ordinary optimizer update was left unchanged. Each pair preserves the exact target cell count, required attachments, connectivity, and 2×2 manifold rule.

All eight first-order compliance estimates and all eight direct reanalyses predicted an improvement. The raw first-order estimates were much larger: −0.145 to −0.336 compliance, versus direct changes from −0.00094 to −0.0566. The median ratio of absolute first-order to direct change is 16.6. On this eight-pair sample, the raw first-order/direct-change Spearman rank correlation is 0.405; the filtered ranking gain/direct improvement correlation is 0.714. This is evidence from one design state, not a topology-quality result or proof that sensitivity error alone explains the poor BESO shapes.

The CPU diagnostic preserved the reference BESO history exactly and selected the same best visited state (iteration 44, compliance 2.8546126798). CUDA selected identical candidate cell pairs. Maximum CPU/CUDA history compliance difference was 1.20e-12 and maximum direct candidate-change difference was 2.47e-12. The realized CPU and CUDA STLs are byte-identical to each other and to the no-probe reference STL. Solid compliance is 2.8697187154 on CPU and 2.869718715406494 on CUDA. Peak RSS was 67,184 KiB on CPU Serial and 290,692 KiB on CUDA, both under the 8 GiB process cap.

## Files

- `case.json`: reproducible 64×32 input with an eight-candidate, once-per-run probe.
- `metrics.json`: summary metrics and CPU/CUDA comparison.
- `cpu/` and `cuda/`: resolved settings, final density VTU and STL, optimization and solid-reanalysis summaries, profile and realization records, optimization history, linear-solve history, timing, and GNU time resource logs.

The short report is [`benchmarks/beso-finite-change-swap-screen.md`](../../../../benchmarks/beso-finite-change-swap-screen.md). The next algorithm step is to implement and validate a finite-variation sensitivity estimator against these direct reanalyses before using it to rank BESO moves.
