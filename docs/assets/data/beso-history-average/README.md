# BESO history averaging experiment

These CPU Serial runs change one implementation detail: BESO now averages the current spatially filtered sensitivity with the previous iteration’s raw spatially filtered sensitivity. They use the existing connected-BESO update, linear SIMP, one-field density-weighted filter, and one thread. Each application was limited to 8 GiB virtual address space and run sequentially.

The 64×32 run has 120 updates. The 128×64 run repeats the 400-update, one-swap late-phase settings. Each folder contains the case, resolved configuration, summary, history, linear solve residuals, timing, GNU time resource report, binary density VTU, topology metrics, preview, and a compact `run.json`.
