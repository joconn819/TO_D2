# Equal-volume BESO, OC, and MMA realized-solid comparison

All three profiles come from 128×64 plane-strain cantilevers with the centered 20% right-face load and full-height left clamp. Each realized solid contains exactly 3,276 cells (39.9902% volume). OC/MMA thresholds account for the 46 clamp/load cells restored by the realization pipeline; BESO already retains those attachments.

The connected BESO field includes a new no-checkerboard update rule. Its exported STL is watertight and independently reanalyzed. Its compliance is still 10.8% higher and p90 local-width proxy is four cells thicker than the OC/MMA results. The BESO run stops at its 120-update limit, so this is a geometry and response diagnostic, not a quality pass.

`metrics.png` and `metrics.json` summarize all three designs. Each method folder includes the optimization and realization cases, density VTU, history, resolved settings, profile mask, watertight STL, realization record, solid-only response/residual record, and reanalysis timing. The member-width proxy is based on medial ridges of the exact Euclidean distance transform; it is a coarse grid-dependent comparison and not a minimum-width certificate. See [the report](../../../../benchmarks/beso-connected-manifold-and-solid-qualification.md).
