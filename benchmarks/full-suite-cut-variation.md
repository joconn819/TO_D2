# Complete verification after cut-cell variations

Serialized Release builds completed under the 4 GiB process cap.
The Serial build passed all 302 CTests in 306.88 s. The CUDA build
passed all 536 CTests in 530.67 s. These counts include the new
fixed-topology geometry variation test.

[Serial log](../docs/assets/data/full-suite-cut-variation-20261224/serial-ctest.log)
and [CUDA-build log](../docs/assets/data/full-suite-cut-variation-20261224/cuda-ctest.log)
record the complete results. The suites use the reference virtual
environment and CAD, tetrahedral and mesh dependency paths. These tests
do not close the scientific scale or convergence gates.

```sh
python3 tools/cmake_build.py BUILD --parallel 1
ctest --test-dir BUILD --output-on-failure
```
