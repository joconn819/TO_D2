# Active-cell point-list density filter foundation

## Scope

`Design/DensityFilterFromPoints.hpp` adds a reusable row-normalized radial
density filter for a caller-supplied set of cell centers and positive cell
measures. It supports one, two, and three spatial dimensions. A spatial hash
builds a compact CSR neighborhood graph on the host; Kokkos kernels apply the
filter, its exact transpose, and the existing one-field sensitivity-filter
rule on the selected execution space. A zero radius selects the identity map.
The density path validates values and can clamp the filtered result to a
configured interval. Source and destination views must use disjoint storage;
overlapping views are rejected.

The weights use

`w_ij = cell_measure_j * max(radius - distance(center_i, center_j), 0)`

followed by row normalization. This preserves constant fields and gives a
volume-weighted average on nonuniform cells. Callers provide only active-cell
centers, so omitted cells such as a re-entrant notch do not enter the filter
graph. A configurable total-neighbor cap bounds the stored graph; invalid
coordinates, measures, radii, empty neighborhoods, and unrepresentable spatial
bin coordinates are rejected.

## Verification

The focused `density_filter_serial` and `density_filter_cuda` tests exercise a
2D L-shaped active-cell fixture, constant preservation, the transpose dot
product, finite sensitivity outputs, radius-zero identity, nonuniform 1D
volume weighting, a 3D point neighborhood, rejection of aliased views, and
rejection of an extreme coordinate-to-radius ratio. Both tests pass with
Kokkos Serial and CUDA. The
CUDA target was rebuilt serially under a 4 GiB process cap with
`CUDA_ROOT` unset and NVCC absent from the invoking shell's `PATH`; the
generated CMake build rule supplied the configured toolkit path and compiled
without NVCC warnings.

## Limits and next step

This is filtering infrastructure only. It is not yet selected by case files
and is not wired into imported-mesh optimization, PDE assembly, optimization
volume accounting, or realization. The imported heat optimization path still
requires regular uniform axis-aligned Q1 quadrilaterals. The next integration
slice is an imported 2D elasticity L-bracket with explicit active cells,
physical boundary groups, exact load/support resultants, and an active-cell
filter wired through the complete objective and volume derivatives. Keep the
current density-weighted BESO filter and gallery presentation unchanged.

This report provides no optimization result, convergence evidence, or
literature reproduction.
