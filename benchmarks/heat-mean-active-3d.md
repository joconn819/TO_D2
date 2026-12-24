# Active mean-temperature constraint in 3D

The unit cube has a full x-min sink, uniform unit heat generation and an
additive intensity-16 source in the upper corner. The mean is measured
over the same corner. A 12³ grid uses a physical filter radius of 0.25.
The baseline, intermediate and final stages each have a 120-update cap.
The latter two restart from the preceding raw design. The final stage
uses a bound of 3.04 and runs on Serial and CUDA.

Independent Q1 reanalysis gives baseline and final means of 3.14637613
and 3.03998881. Final compliance is 3.38292706 and the fitted response
multiplier is 0.26428. The final normalized projected stationarity
estimate is 0.02145, above the 1e−4 threshold. The runs reach their
update limits. The two backends agree in exported density and within
9e−16 in objective history. This is an active-constraint integration
check with incomplete stationarity qualification.

The [archive](../docs/assets/data/heat-mean-active-3d-20261224/) contains
the stage outputs and independent checks. Run the case files in stage
order with `tools/topd2.py run`, using the archived output directories
for the restarts. Run `python3 benchmarks/check_heat_mean_active_3d.py`
with NumPy and SciPy to repeat the response and parity checks.
