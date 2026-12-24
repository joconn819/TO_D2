# Active mean-temperature constraint in 2D

The unit square has a full left-edge sink, uniform unit heat generation
and an additive intensity-eight source in the upper-right quarter of each
coordinate. The response is mean temperature in that same region. The
32×16 baseline uses a loose bound and 120 MMA updates. Its raw design
initializes a second 120-update run with a bound of 4.6 and move limit 0.05.
Both Serial and CUDA design backends use the same starting design.

The baseline mean is 4.70485829. The constrained mean is 4.60000002
in independent Q1 reanalysis of the exported Float32 density. Compliance
changes from 6.40054998 to 6.40354649. The native fitted response
multiplier is 0.59804, with six free variables and normalized projected
stationarity below 1e-13. This is a discrete estimate on a heavily
bound-active field. The optimizer still reports an iteration limit.
No mesh-independent optimum or optimizer stopping guarantee follows.

The [archive](../docs/assets/data/heat-mean-active-20261224/) includes
resolved cases, histories and the independent check. Run the two case
files in `cases/` using `tools/topd2.py run`, first generating the
baseline at its archived path. Run
`python3 benchmarks/check_heat_mean_active.py` with NumPy and SciPy
available to repeat the Q1 and backend checks. Quadrature-point region
selection matches the native convention. The independent check accounts
for Float32 export precision.
