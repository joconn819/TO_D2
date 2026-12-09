# 512×256 2D heat scale probe protocol

This is the frozen input pair for Stage 2 task [2.A.6](https://joconn819.github.io/TO_D2/plan.html#task-2-a-6). It uses the existing unit-square uniform-source, centered-left-edge-sink thermal-compliance problem at 512×256 cells, with volume fraction 0.4 and physical density-filter radius 0.015625. Both use CPU Serial, one thread, OC, CGJacobi, relative solver tolerance 1e-8, a 3,000 iteration cap, normal output, and two outer updates. The only change between cases is assembled versus matrix-free operator representation.

- [Assembled case](../cases/heat-uniform-square-center-sink-512x256-assembled.json)
- [Matrix-free case](../cases/heat-uniform-square-center-sink-512x256-matrix-free.json)

Run sequentially under the same large-tier gates as elasticity: at most 48 GiB peak host RSS and 60 minutes. Confirm case preflight estimates exactly 131,072 design cells and records solver/discretization details. Before comparing the updated designs or scheduling 20-update runs, compare iteration-zero thermal compliance and volume. This is the initial uniform-density fixed-design state; the app does not expose a standalone fixed-density heat solve yet. Require matching initial objective within 1e-8 relative difference, identical initial volume, successful state residuals below 1e-8, two completed updates, expected output artifacts, and schema-current manifests. Preserve a failed record and stop before the longer runs if either variant fails any check or approaches a resource gate.

The geometric sink is the centered 5% interval on the left edge. The filter radius is frozen at 0.015625 (8 cell widths in x and 4 in y) to keep neighbor storage bounded at this 131,072-cell case; it is not the same physical filter setting as the elasticity comparison. These are heat scale probes and fixed-design parity checks, not convergence or performance claims.
