# Implicit elasticity nested density pilot

A plane strain plate with a circular hole and a clamped edge uses a sampled
level set, cut-cell quadrature, Nitsche boundary terms and ghost stabilization.
The free-interface elasticity model accepts cellwise physical density. Its
compliance derivative contracts the unscaled material and clamp matrices with
the state; the ghost term is independent of density. Cut-cell area weights
enter both volume and the design filter.

The 33×17 fixture has 488 active cells. A radius 0.15 filter and one-volume MMA
run reduce compliance from 438.19412 to 143.41458 in 30 updates at volume 0.4.
The stop is the iteration limit. Interior and cut-cell centered differences
agree with the filtered gradient to 9.44e−7 relative or better. The final
serial residual is 9.69e−14.

Serial and CUDA execute the filter and MMA design updates in their selected
Kokkos space; cut assembly and the state solve run on CPU. The maximum
history compliance gap is 6.17e−11 and final physical density gap is
6.53e−12. This is backend parity for a bounded fixture, not a converged
optimization or a GPU PDE solve.

```sh
ulimit -v 4194304
python3 tools/cmake_build.py BUILD --target implicit_elasticity_nested_nand --parallel 1
BUILD/implicit_elasticity_nested_nand SERIAL_OUT
CUDA_BUILD/implicit_elasticity_nested_nand CUDA_OUT --cuda
python3 tools/compare_implicit_elasticity_backends.py SERIAL_OUT CUDA_OUT
```

Use the executable path under the configured build tree (some builds place
it in `verified-bin`) and the CUDA toolkit runtime library path as needed.
The [archive](../docs/assets/data/implicit-elasticity-backend-parity-20261216/)
includes histories, fields, resource traces and binary/source hashes.
