# Full verification after seeded shape reanalysis

Both Release trees were built with `python3 tools/cmake_build.py BUILD --parallel 1`
under a 4 GiB address-space cap. The complete Serial suite passed 337 tests
in 346.41 seconds. The CUDA-build suite passed 571 tests in 573.36 seconds.
The CUDA-build suite includes its configured backend tests.

[Build and test logs](../docs/assets/data/full-suite-seeded-shape-20261224/)
record the results. Tests ran sequentially with the repository reference
Python dependencies and one-thread settings.
