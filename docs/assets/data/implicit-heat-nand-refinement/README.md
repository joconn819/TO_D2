# Reoptimized nested cut-heat mesh ladder

The fixed-density and reoptimized mesh studies use the nested 33×29 pilot's
bilinear level-set interpolant. The optimized 65×57, 129×113, and 257×225 cases each
start uniformly at volume 0.40, retain the physical filter radius 0.16, and
reach the five-update `1e−3` design-change stop. Neither transfers optimizer
state from the preceding grid.

The machine-readable [`summary.csv`](summary.csv) includes the coarse pilot
and refined results, plus the fixed-field prolongation baseline at each refined
mesh. A fuller discussion and reproduction commands are in the
[mesh-refinement report](../../../../benchmarks/implicit-heat-nested-mesh-refinement.md).

- [65×57 case, history, fields, resolved settings, and resources](../implicit-heat-nand-refinement-65x57/README.md)
- [129×113 case, history, fields, resolved settings, and resources](../implicit-heat-nand-refinement-129x113/README.md)
- [257×225 case, history, fields, resolved settings, and resources](../implicit-heat-nand-refinement-257x225/README.md)
- [Fixed-density cut-grid refinement through 257×225](../implicit-heat-cut-refinement/)

All refined results are independent uniform-start optimization runs, not a
common-optimum or topology-convergence study.
