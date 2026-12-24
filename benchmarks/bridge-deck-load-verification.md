# Bridge deck load and support verification

The 2D bridge adaptation has a 5×1 envelope, a passive top deck of
thickness 0.125, and fixed bottom end strips of width 0.25. Uniform
vertical traction on the top edge has resultant −1 and moment −2.5
about the origin. Plane strain is used. The 3D adaptation has a 5×1×1
envelope, a 0.25-thick deck and the same end-strip width.

An independent Q1 assembly freezes the native 40×8 design and subdivides
each cell once in each direction. Compliance is 44.68127 and 46.30741.
The applied force and moment match the analytical integrals at both
levels. The largest force and moment imbalances are 2.54e−12 and
6.35e−12. Native compliance agrees within 3.3e−12 relative.
The change in compliance under refinement remains about 3.64%.
These results qualify the load integration and equilibrium on this
adaptation. They do not establish mesh convergence or reproduce the
published bridge topology.

The [2D results](../docs/assets/data/bridge-frozen-2d-20261224/reference.json)
and [3D frozen study](bridge-frozen-3d.md) record the checks.
Reproduce the 2D result with NumPy and SciPy.

```sh
python3 benchmarks/check_bridge_frozen_2d.py \
  --case cases/bridge-local-elasticity-2d.json \
  --design docs/assets/data/bridge-reference-20261216/native-2d-run/bridge-local-elasticity-2d.design.csv \
  --executable build/repo-serial/projection-bin/topd2
```
