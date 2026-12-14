# Nested NAND optimization on a sampled cut-heat domain

## Scope

This is the first nested density-optimization pilot on a fixed sampled cut domain. Each design evaluation solves the cut heat equation, reads the cut-integrated compliance and volume derivatives, and maps both gradients through the transpose of the same cut-area-weighted density filter. A one-constraint MMA update changes the cellwise design. The PDE state is not an optimizer variable, so this is NAND rather than the existing full-space SAND pilot.

The case is the off-center ellipse centered at `(0.12,-0.08)` with semiaxes `(0.72,0.43)` on a 33×29 sampled grid over `[-1.2,1.3]×[-1.1,1.1]`. It uses source 4, SIMP `p=3`, minimum density 0.05, conductivity ratio 0.02, Nitsche penalty 10, ghost penalty 0.5, filter radius 0.16, move limit 0.15, and maximum cut-volume fraction 0.40. The optimizer requires five consecutive updates below a `1e−3` maximum design change and is capped at 80 updates.

## Nested result and derivative checks

| Active cells | State DoFs | Updates | Stop | Compliance, initial→final | Final volume | Final state residual / heat balance |
|---:|---:|---:|---|---:|---:|---:|
| 190 | 223 | 64 | Design change | 6.13569567→2.78476948 | 0.400000 | 5.53e−14 / 5.83e−14 |

The volume constraint remains exactly at its limit. In addition to the run, the benchmark checks the filter-transposed compliance and volume derivatives by centered full PDE re-solves on a nonuniform design:

| Cell | Represented cut fraction | Compliance-gradient relative error | Volume-gradient relative error |
|---|---:|---:|---:|
| Fully inside | 1.0 | 1.32e−9 | 2.71e−10 |
| Boundary cut | 0.005822 | 3.03e−7 | 2.23e−7 |

The full 64-step history, final design/physical densities, sampled field, gradient checks, and resource record are in [`docs/assets/data/implicit-heat-nand-pilot/`](../docs/assets/data/implicit-heat-nand-pilot/). The complete refinement run takes 54.41 s and peaks at 349,084 KiB under a 4 GiB process limit.

## Independent conformal reanalysis

The final cut-cell physical density is transferred to an independent conformal P1 mesh by assigning each conformal quadrature point the value from its nearest active cut-cell center. Both methods use the same analytic ellipse boundary, homogeneous Dirichlet data, source, SIMP law, and density map. This transfer is explicit and remains one source of discrepancy.

| Conformal radial×angular cells | DoFs | Compliance | Projected volume | State RMS vs cut samples | Symmetric relative compliance gap | Heat-balance error |
|---|---:|---:|---:|---:|---:|---:|
| 16×128 | 2,049 | 3.25743018 | 0.399563 | 0.1817 | 14.5% | 2.58% |
| 32×256 | 8,193 | 3.34147597 | 0.399630 | 0.2015 | 16.7% | 2.03% |
| 64×512 | 32,769 | 3.37990800 | 0.399685 | 0.2121 | 17.6% | 1.18% |
| 128×1024 | 131,073 | 3.39953222 | 0.399665 | 0.2174 | 18.1% | 0.624% |

The conformal response continues to shift: the common-point state RMS change from 64×512 to 128×1024 is `9.00e−3`. The finest response has an 18.08% symmetric relative compliance gap, equivalent to 22.08% relative to the cut response. It does not match the coarse cut result, and this comparison is not yet a parity or convergence pass. The conformal heat-balance error falls with refinement but remains 0.624%, too large to qualify the independent flux calculation.

## Status and reproduction

This establishes a bounded nested NAND pilot and validates the mapped derivatives at an interior cell and a very small boundary cut. It does not establish optimizer stationarity beyond the stated design-change stop, start robustness, mesh convergence, or cut/conformal equivalence. The API is now connected to a dedicated sampled-heat case mode (`cases/implicit-ellipse-heat-nested-nand.json`), with case validation, staged inputs, and CSV/JSON output. `topd2` compiles with the new CLI path. The case-file optimizer has not been run, so the archived API pilot remains the only optimization result. The model and case cap the active design at 512 cut cells. A matched transfer study shows that an O(1) containing-background-cell lookup exactly reproduces the prior nearest-center field at all tested conformal points, while reducing the 128×1024 reanalysis from 41.82 s to 1.91 s. The response mismatch remains, so geometry and flux quadrature still need resolution before using this pilot as a cut-domain reference.

Build serially and run:

```sh
cmake --build build/repo-serial --target implicit_heat_nested_nand --parallel 1
build/repo-serial/implicit_heat_nested_nand OUTPUT_DIRECTORY
```

The benchmark source is [`implicit_heat_nested_nand.cc`](implicit_heat_nested_nand.cc); the optimizer API is in [`ImplicitHeatNested2D.cc`](../Models/ImplicitHeatNested2D.cc). The 128×1024 conformal solve is one fixed-density reanalysis; it does not restart or advance the stopped production SAND optimizer.
