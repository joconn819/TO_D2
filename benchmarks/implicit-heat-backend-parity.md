# Implicit heat design backend parity

The fixed sampled ellipse runs the same nested density optimization with
Serial and CUDA design backends. The area weighted filter, its transpose and
MMA updates execute in the selected Kokkos execution space. Cut-cell
assembly and the heat state solve remain on the CPU. Host/device copies are
explicit at the PDE boundary.

Both runs stop at the design-change tolerance after 64 updates on 190 active
cells. Across 64 history rows the maximum compliance difference is 6.22e−15,
volume difference 3.34e−16, and design-change difference 7.80e−13. Final
physical density differs by at most 1.23e−15. The CUDA device was an RTX 4060
Laptop GPU. These results qualify design backend parity for this fixture,
not GPU cut-cell PDE execution or performance.

Build the target serially in each configured build tree, then run:

```sh
ulimit -v 4194304
python3 tools/cmake_build.py BUILD --target implicit_heat_nested_nand --parallel 1
BUILD/implicit_heat_nested_nand OUT_SERIAL
BUILD_CUDA/implicit_heat_nested_nand OUT_CUDA --cuda
python3 tools/compare_implicit_heat_backends.py OUT_SERIAL OUT_CUDA
```

The [archive](../docs/assets/data/implicit-heat-backend-parity-20261216/)
contains both histories, densities, resource traces, executable hashes and
the comparison. CUDA runs require the configured toolkit runtime library
directory on the loader path.
