# Source-aligned bridge quarter-domain pilot

Zegard and Paulino's [Figure 12 and Section 4.3.2](https://doi.org/10.1007/s00158-015-1274-4)
specify a 440×88×88 domain, a passive slab of thickness 2, bottom
support strips of length 17, a radius of 5.28, Poisson ratio 0.3,
a modulus floor of 10⁻⁹, and a 0.1 design-domain volume fraction.
The reported penalty sequence is 1, 2, 3, 3.5, 4, 4.25. The published
quarter model is 220×44×88 elements.

This independent Q1 pilot normalizes lengths by 88 and uses symmetry on
the two quarter planes. It inserts grid planes at the support and slab
boundaries, retaining their exact dimensions. It uses 51×10×21
rectilinear cells, a cell-center volume-weighted linear filter, a
unit full-domain resultant, and an OC move limit of 0.1. These numerical
choices and the short continuation stages are adaptations. The source's
mesh, filter quadrature, and optimized topology are not reproduced.

The [60-update screen](../docs/assets/data/bridge-source-pilot-20261224/results.json)
has 10 updates per stage. The final quarter compliance is 11.20588,
design volume fraction is 0.1, and final maximum design change is 0.1.
All stages reached the update cap. Maximum free residual was 4.995e−9
and maximum force or moment imbalance was 2.53e−10. The filtered
directional derivative differs from finite differences by 6.23e−7
relative. A separate small full-domain assembly checks that its compliance
is four times the quarter result. The final saved design is reassembled
for verification. Stationarity, mesh convergence and agreement with
the published topology remain open.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 benchmarks/bridge_source_pilot.py --steps 10 --output /tmp/bridge-source.json
python3 benchmarks/bridge_source_pilot.py --output /tmp/bridge-source.json --verify
python3 -m unittest discover -s tests -p test_bridge_source_pilot.py
```
