# Cube with a localized sink

This is an adaptation of Problem 1 in [Park et al., Conceptual design of efficient heat conductors](https://mae.osu.edu/sites/default/files/2023-04/engopt_19_heat.pdf), §3.1. The unit cube has uniform heat generation and a centered isothermal patch on x-min; other faces are insulated. The single material has conductivity 1, SIMP p=3 and volume target 0.25. The cases use a volumetric source of 0.01, a chosen patch spanning [0.25, 0.75] on each in-face axis, a filter radius of 1.2 cell lengths, and move limit 0.2. The paper describes nodal loads; its exact load normalization and sink discretization have not been established here. The paper's OC damping and native OC conventions may differ. These are adaptations, not numerical reproductions.

## Independent response checks

The standalone SciPy Q1 assembler integrates the source and conductivity and selects sink faces by cell center, matching the native patch convention. Initial and saved final density responses are checked independently against the native history. Both heat balance and free residual are reported.

| Grid | Native updates / stop | Initial compliance | Final compliance | Final relative difference |
|---|---|---:|---:|---:|
| 10³ | 77 / change tolerance | 0.0028988541 | 0.00039760215 | 1.42e-8 |
| 20³ | 100 / iteration limit | 0.0037551723 | 0.00029856560 | 1.29e-8 |

The largest independent free residual is 3.95e-13 and heat imbalance
3.02e-14. The center-selection rule gives 6×6 sink faces at 10³ and 10×10
at 20³: physical footprints differ. The 20³ design change is 0.1010 at the
cap. The response difference is not a convergence estimate.

The separate 12³/24³ unit-source, volume-0.4 screens use a fixed physical
filter radius 0.2 and 20 updates. Their final compliances are 2.02222 and
2.03759; the independent final differences are 4.93e-9 and 9.38e-10. They
remain fixed-budget screens.

## Solid extraction

The native 20³ threshold-0.25 extraction rejects disconnected voxels. A
separate cleanup removes only components without attachment cells and rejects
non-manifold edge or point contacts. At 0.25, 137 components become one after
removing 200 of 2,180 cells, but the surface is still non-manifold. Thresholds
0.3–0.7 also fail the surface check. At 0.8, cleanup removes 20 of 980
cells and produces a valid 960-cell surface. This changes the retained volume
to 0.12. Solid-only reanalysis gives compliance 1.4173e-6, generated heat
0.0012, free residual 2.27e-13 and heat imbalance 4.99e-17. Its source acts
only on retained material, so its compliance is not directly comparable to
the full-domain density objective. This qualifies the checked extraction and
balance, not the paper's threshold or a mesh independent optimum.

The [archive](../docs/assets/data/heat-local-sink-3d-reference-20261216/)
contains histories, fields, reference responses, resource traces, failed
threshold audits, and the cleaned solid and reanalysis. Reproduce the cleanup:

```sh
python3 tools/clean_voxel_components_3d.py \
  docs/assets/data/heat-local-sink-3d-reference-20261216/heat-park-center-sink-3d-20.vtu \
  cases/heat-park-center-sink-3d-20.json /tmp/heat-clean/solid --threshold 0.8
```
