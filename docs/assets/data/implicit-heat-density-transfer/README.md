# Cut-cell to conformal density transfer comparison

This bounded study reanalyzes the archived final physical density from the
nested heat pilot. It compares the original nearest-active-cell-center lookup
with an O(1) background-cell lookup. The latter uses `active_index_by_background_cell`
and the density of the containing active cell; points in inactive source cells
receive the declared minimum density. It transfers the same piecewise-constant
cell field without constructing a new optimized design.

## Results

At all four conformal meshes, both methods produce identical density volume,
compliance, sampled state, algebraic residual, and heat balance. This confirms
that nearest-center interpolation was not the source of the cut/conformal
response gap for this ellipse. At 128×1024, both methods give:

- 131,073 P1 DoFs and compliance 3.39953222119, versus cut compliance
  2.78476948211;
- transferred density volume fraction 0.3996649102, versus cut volume 0.4;
- sampled-state RMS difference 0.21736335;
- algebraic residual 8.47e−15 and heat-balance error 0.6235%. Heat input is
  integrated over the actual conformal mesh with its volume quadrature.

The symmetric relative compliance difference is 18.08% (the difference divided
by the larger response); relative to the cut response, conformal compliance is
22.08% higher. The transfer change does not reduce this mismatch.

A single fine-mesh timing comparison gives 40.926 s for nearest-center lookup
and 1.898 s for containing-cell lookup (21.6× faster), at identical results.
The full four-resolution process took 56.89 s and peaked at 366,480 KiB; a
separate fine-only process took 42.78 s and peaked at 366,604 KiB under a 4 GiB
virtual-memory cap. These are single-run timings, not repeat medians.

## Reproduction

Build serially, then run the fixed-density transfer study. Neither command
starts an optimizer:

```sh
cmake --build build/repo-serial --target implicit_heat_density_transfer --parallel 1
build/repo-serial/implicit_heat_density_transfer \
  docs/assets/data/implicit-heat-nand-pilot \
  docs/assets/data/implicit-heat-density-transfer/comparison.csv
```

The full mesh ladder is in [`comparison.csv`](comparison.csv). The separately
timed 128×1024 pair is in [`fine-comparison.csv`](fine-comparison.csv). Full
ladder and fine-only process resource records are in [`resource.txt`](resource.txt)
and [`fine-resource.txt`](fine-resource.txt). The standalone
source is [`implicit_heat_density_transfer.cc`](../../../../benchmarks/implicit_heat_density_transfer.cc).

This isolates the density lookup on one archived design and one analytic
ellipse. It does not resolve the difference caused by the cut/conformal domain
or flux discretizations, and it is not a mesh-convergence or optimization
qualification.
