# Full build and test checkpoint

Both complete Release builds passed with one compile job and a 4 GiB
address-space cap. Serial passed 299 tests in 309.04 s and the CUDA build
passed 533 tests in 530.98 s. The suite ran sequentially with
`HWLOC_COMPONENTS=-gl` to prevent an unavailable X display from blocking
hardware discovery, and with one thread per runtime. The CUDA build also
runs tests marked Serial.

A teardown failure in the stress-gradient executable was traced by
Valgrind to duplicate Kokkos global objects from the standalone static
library and deal.II. Linux links now hide standalone Kokkos archive
symbols. The relinked focused test reported zero Valgrind errors.

The CUDA build's generated-rule test now uses the current CMake target
list, excluding stale target directories. The heat SAND convergence test
checks the iteration budget, stationarity, feasibility and an objective
ceiling of 10.7. The Serial build reached 10.11305 in 536 updates and the
CUDA build's Serial run reached 10.61933 in 679 updates. These distinct
stationary solutions differ in objective by 5.01%. The ceiling is a
regression screen for these runs and does not establish equal solution
quality. The former exact iteration and objective assertions were
specific to one build trajectory.

The [logs](../docs/assets/data/full-suite-20261224/) record the completed
suites and focused memory check. This checkpoint verifies the registered
tests, including bounded bracket stress cases. It does not close the
remaining convergence, scale or release qualification gates.
