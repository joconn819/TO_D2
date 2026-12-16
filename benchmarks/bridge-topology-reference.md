# Bridge topology adaptation

The starting point is Zegard and Paulino, [Bridging topology optimization and
additive manufacturing](https://paulino.scholar.princeton.edu/sites/g/files/toruqf6546/files/documents/SMO_16_BridgingTopologyOptimization_0.pdf#page=10),
Figure 12. Its 3D example has a passive top slab, two fixed bottom strips,
and a distributed vertical load. The source uses a 440×88×88 grid, slab
height 2, strip length 17, Poisson ratio 0.3 and design volume fraction 0.1.

The independent Q1 adaptation uses a 5×1 envelope in 2D and 5×1×1 in 3D.
Both have fixed bottom strips of width 0.25 and a passive top layer, of
thickness 0.125 in 2D and 0.25 in 3D. A uniform top traction has resultant
−1. The 2D model uses plane strain. The physical filter radius is 0.30,
the linear cone filter excludes the passive deck, the SIMP exponent is 3,
the modulus floor is 0.001, and the design volume target is 0.30. These
choices differ from the source. The script is an adaptation, not a
reproduction of its published topology.

| Grid | Updates | Final compliance | Stop |
|---|---:|---:|---|
| 40×8 | 42 | 12.8059 | change < 0.01 |
| 80×16 | 60 | 13.4478 | iteration limit |
| 20×4×4 | 46 | 8.8752 | change < 0.01 |
| 40×8×8 | 56 | 10.2142 | change < 0.01 |

The finest 2D change is 0.0122. The 2D and 3D compliance changes are
+5.01% and +15.09%; threshold agreement after conservative restriction is
99.38% and 95.0%. The responses do not establish mesh convergence.
All histories pass volume, free residual and force balance gates of 1e−8.
Directional compliance derivatives agree with finite differences within
1.3e−7 relative. The independent optimizer uses an OC update with a 0.05
move limit. Native 2D and 3D local transfer cases now support bottom end
strips and top traction. Six-update adaptive runs pass volume and residual
gates and replay byte for byte. The 40×8 and 20×2×4 native initial responses
match independent Q1 assembly within 1.62e−12 and 1.30e−13 relative;
filtered derivative checks pass within 4.0e−8 on the coarse cases and
1.4e−7 on the refined 2D case. These native cases use the
local transfer projected update, so their trajectories differ from the OC
reference. The native 80×16 initial response also matches within 4.93e−12 and its
six-update run passes the gates. Source matching, native 3D refinement and
solid reanalysis remain open.

The [run archive](../docs/assets/data/bridge-reference-20261216/) contains
histories, densities and transfer comparisons. With NumPy and SciPy:

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 benchmarks/bridge_topology_reference.py --dimension 2 --output /tmp/bridge-2d.json
python3 benchmarks/bridge_topology_reference.py --dimension 2 --refinement 2 --output /tmp/bridge-2d-fine.json
python3 benchmarks/compare_bridge_refinement.py /tmp/bridge-2d.json /tmp/bridge-2d-fine.json
python3 benchmarks/bridge_topology_reference.py --dimension 3 --output /tmp/bridge-3d.json
python3 benchmarks/bridge_topology_reference.py --dimension 3 --refinement 2 --output /tmp/bridge-3d-fine.json
python3 benchmarks/compare_bridge_refinement.py /tmp/bridge-3d.json /tmp/bridge-3d-fine.json
```

Native case inputs: `cases/bridge-local-elasticity-2d.json` and
`cases/bridge-local-elasticity-3d.json`. The independent comparison is
reproducible with `benchmarks/check_bridge_native.py`.
