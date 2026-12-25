# 192×192 cut-elasticity preflight

The Stage 7 fixed-density preconditioner comparison at 192×192 remains
blocked by the existing 12,000-displacement-DoF model guard. The
[preflight](../docs/assets/data/cut-elasticity-192-preflight-20261224/preflight.json)
counts shared Q1 vertices of active cells for the three archived ellipse
placements. It reproduces the 173×153 native counts of 11,440, 11,436
and 11,424. Each proposed 192×192 placement needs 15,802 displacement DoFs.

No 192×192 elasticity solve was launched. The guard remains in place.
The 192×192 heat comparison and the smaller elasticity Chebyshev screen
are already recorded in the [heat report](implicit-heat-chebyshev-comparison.md)
and [elasticity report](implicit-elasticity-cut-chebyshev.md).
Qualifying a larger elasticity state solve requires a measured memory and
runtime envelope before changing the guard. The production optimizer
remains stopped.

```sh
build/reference-venv/bin/python benchmarks/cut_elasticity_resolution_preflight.py --output /tmp/preflight.json
build/reference-venv/bin/python -m unittest discover -s tests -p test_cut_elasticity_resolution_preflight.py
```
