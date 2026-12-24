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
six-update run passes the gates. Source matching and native 3D refinement remain open.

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

## 3D bridge slab solid check

The independent 20×4×4 and 40×8×8 fields also undergo a sharp-solid
threshold sweep. The deck and both bottom support strips are preserved;
unanchored components are removed and disconnected anchors are rejected.
Full-material Q1 elasticity applies a uniform top load of resultant −1.
At threshold 0.5 both surfaces pass closure and manifold checks. Coarse
and fine solid compliances are 7.14565 and 7.69756; retained volume fractions
are 0.5 and 0.4875. The fine free residual is 3.84e−13, force imbalance
9.87e−14 and moment imbalance 2.80e−13. These fractions exceed the nominal
combined deck and design volume of 0.475. The result does not qualify
volume or mesh convergence. The native local transfer path retains its
216-cell 3D limit; these refined fields come from the independent OC solver.

The [archive](../docs/assets/data/bridge-reference-20261216/) records all
thresholds. Reproduce with `benchmarks/bridge_solid_reference.py` and the
archived `bridge-3d.json` or `bridge-3d-refined.json`.

## 2D bridge solid check

The same threshold sweep now reanalyzes the 40×8 and 80×16 plane-strain
fields. It preserves the deck and bottom strips, removes unanchored cells,
checks the planar boundary loops, and applies the unit top resultant to
full-material Q1 cells.

| Threshold | 40×8 compliance | 80×16 compliance | 40×8 volume | 80×16 volume |
|---:|---:|---:|---:|---:|
| 0.3 | 6.8053 | 7.1026 | 0.50625 | 0.50000 |
| 0.4 | 7.4311 | 7.6930 | 0.44375 | 0.44219 |
| 0.5 | 31.1354 | 47.7101 | 0.38750 | 0.38125 |
| 0.6 | 51.6334 | 62.7399 | 0.33750 | 0.33438 |

All eight masks have valid boundary loops and pass equilibrium gates.
The nominal combined volume is 0.3875. At threshold 0.5 the solid response
is much worse than the density response and worsens with refinement.
Connectivity alone does not establish a satisfactory solid design.

Run the sweep using `benchmarks/bridge_solid_reference.py` with either
archived 2D field and repeated `--threshold` arguments.

## Stress on retained bridge cells

The same full-material Q1 solves sample von Mises stress at every tensor
Gauss point. Plane strain includes the out-of-plane normal stress. Uniform
cells and Gauss weights give equal sample volumes. RMS and the fourth-power
mean use the retained solid volume as the denominator.

| Grid at threshold 0.5 | RMS | Fourth-power mean | Sampled peak |
|---|---:|---:|---:|
| 40×8 | 3.3736 | 5.2547 | 14.1222 |
| 80×16 | 4.4606 | 8.0003 | 24.0255 |
| 20×4×4 | 1.6194 | 2.0409 | 3.8155 |
| 40×8×8 | 1.7190 | 2.2300 | 6.0825 |

Both design and analysis grids change here. These peak increases cannot
establish convergence at fixed geometry. The four archived files ending
in `-stress.json` record equilibrium and all three measures for each
threshold. Reproduce from the repository root with NumPy and SciPy installed.

```sh
archive=docs/assets/data/bridge-reference-20261216
for field in bridge-2d bridge-2d-refined bridge-3d bridge-3d-refined; do
  python3 benchmarks/bridge_solid_reference.py "$archive/$field.json" \
    --threshold 0.3 --threshold 0.4 --threshold 0.5 --threshold 0.6
done
```

## Volume-limited connected solids

The [volume repair screen](../docs/assets/data/bridge-volume-repair-20261224/results.json)
uses the four archived bridge fields. It starts from a 0.4 threshold, preserves
the deck and both support strips, and discards unanchored components. It removes
low-energy cells in batches while checking connectivity and surface validity.
A bounded search then tests equal-volume swaps against full-material solid
compliance. The ranking uses an ersatz Q1 solve. Accepted swaps must improve
the sharp-solid solve and preserve a valid surface. The budget includes the
passive deck and is rounded down to whole cells.

| Grid | Solid volume | Solid compliance | Maximum sampled von Mises |
|---|---:|---:|---:|
| 40×8 | 0.3875 | 8.0471 | 6.8664 |
| 80×16 | 0.3875 | 8.1990 | 9.4294 |
| 20×4×4 | 0.4750 | 9.3431 | 4.6378 |
| 40×8×8 | 0.4750 | 7.3656 | 6.2390 |

All four masks pass surface, attachment, volume and equilibrium checks.
Maximum force, moment or free-residual error is 2.15e−12. The selected masks
are saved with the results. The search uses at most 12 swap iterations and
stops if its candidate set yields no improvement. These are heuristic
realizations of the independent OC fields. The 2D fine optimization remains
iteration-limited, and neither the mask search nor these two-grid comparisons
establishes global optimality or mesh convergence. Sampled stress rises on
the finer grids.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/assets/data/bridge-reference-20261216
python3 benchmarks/bridge_volume_repair.py \
  "$p/bridge-2d.json" "$p/bridge-2d-refined.json" \
  "$p/bridge-3d.json" "$p/bridge-3d-refined.json" --output /tmp/bridge-repair.json
python3 benchmarks/bridge_volume_repair.py \
  "$p/bridge-2d.json" "$p/bridge-2d-refined.json" \
  "$p/bridge-3d.json" "$p/bridge-3d-refined.json" --output /tmp/bridge-repair.json --verify
python3 -m unittest discover -s tests -p test_bridge_volume_repair.py
```
