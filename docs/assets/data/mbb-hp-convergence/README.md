# Half-MBB Q1/Q2 ladder artifacts

Seven fixed-density half-MBB CPU Serial runs share the 3×1 geometry, half-volume uniform density, linear SIMP, point load, supports, physical filter radius, and assembled SparseDirectUMFPACK solver. Each run folder contains its case and resolved configuration, scale manifest, optimization history, direct state-solve trace with recomputed true residual, application phase timings, GNU time report, and summary. The cells and polynomial order are the only case changes.

All runs used one thread and a sequential 8 GiB virtual-address-space cap. Use the renderer at `tools/render_mbb_hp_convergence.py` with the `manifests/` folder to reproduce the compliance-versus-DoFs chart.
