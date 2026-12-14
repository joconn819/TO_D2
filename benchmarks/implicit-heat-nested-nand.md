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

The final cut-cell physical density is transferred to an independent conformal P1 mesh by assigning each conformal quadrature point the value from its nearest active cut-cell center. Both methods use the same analytic ellipse boundary, homogeneous Dirichlet data, source, SIMP law, and density map. This transfer is explicit and remains one source of discrepancy. Conformal heat input is now integrated over its actual triangulated area with the same volume quadrature used for the response; the 0.6235% balance error no longer compares polygon flux against the analytic ellipse area. The cut solver still uses the sampled bilinear boundary, so the geometry mismatch remains.

| Conformal radial×angular cells | DoFs | Compliance | Projected volume | State RMS vs cut samples | Symmetric relative compliance gap | Heat-balance error |
|---|---:|---:|---:|---:|---:|---:|
| 16×128 | 2,049 | 3.25743018 | 0.399563 | 0.1817 | 14.5% | 2.58% |
| 32×256 | 8,193 | 3.34147597 | 0.399630 | 0.2015 | 16.7% | 2.03% |
| 64×512 | 32,769 | 3.37990800 | 0.399685 | 0.2121 | 17.6% | 1.18% |
| 128×1024 | 131,073 | 3.39953222 | 0.399665 | 0.2174 | 18.1% | 0.6235% |

The conformal response continues to shift: the common-point state RMS change from 64×512 to 128×1024 is `9.00e−3`. The finest response has an 18.08% symmetric relative compliance gap, equivalent to 22.08% relative to the cut response. It does not match the coarse cut result, and this comparison is not yet a parity or convergence pass. The conformal heat-balance error falls with refinement but remains 0.6235%, too large to qualify the independent flux calculation.

## Fixed-density cut-grid refinement

To separate the coarse cut solve from the conformal response, the archived 33×29 bilinear level-set interpolant was sampled on nested 65×57, 129×113, and 257×225 grids. This preserves the represented zero contour; the archived cellwise physical density is prolonged unchanged to each active child cell. Every active refined cell was verified to have an active parent. No design update or optimizer was run.

| Refinement | Grid nodes | Active cells | State DoFs | Inside area | Density volume | Compliance | State RMS vs previous | Relative compliance change vs previous | Residual / heat balance |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 33×29 | 190 | 223 | 0.96898103 | 0.40000000 | 2.78476948 | — | — | 5.51e−14 / 5.84e−14 |
| 1 | 65×57 | 686 | 747 | 0.96898097 | 0.40000000 | 3.18595029 | 0.16067 | 14.41% | 2.68e−14 / 5.08e−14 |
| 2 | 129×113 | 2,641 | 2,761 | 0.96898096 | 0.40000000 | 3.33574282 | 0.04450 | 4.70% | 8.20e−15 / 1.90e−13 |
| 3 | 257×225 | 10,333 | 10,570 | 0.96898096 | 0.40000000 | 3.37573266 | 0.01044 | 1.20% | 5.33e−15 / 4.35e−13 |

The area changes by less than `7e−8` across the ladder, and the cut-volume fraction remains 0.4 to the reported precision. Compliance and common-point states continue to move toward the conformal fine-mesh response: the finest cut result is 0.70% below the 128×1024 conformal compliance of 3.39953222. This reduces the apparent coarse cut/conformal compliance gap substantially, but it does not establish parity: the cut ladder holds the coarse bilinear geometry and piecewise-constant density fixed, while the conformal reference uses the analytic ellipse and a different flux discretization. The largest cut solve took 0.59 s and peaked at 100,624 KiB under a 4 GiB virtual-memory cap. Inputs, metrics, command, and resource record are in [`docs/assets/data/implicit-heat-cut-refinement/`](../docs/assets/data/implicit-heat-cut-refinement/).

## Status and reproduction

This establishes a bounded nested NAND pilot, validates mapped derivatives at an interior cell and a small boundary cut, and adds fixed-density plus reoptimized cut-grid refinement. The case-file optimizer now runs on 65×57, 129×113, and 257×225 grids, reaching the five-update `1e−3` design-change stop after 255, 520, and 493 updates. The refined runs start uniformly and independently; optimizer state is not transferred. The case default remains 512 active cells, while the model and validator now allow an explicitly configured cap up to 16,384 for refined cases, while the default remains 512. These results do not establish topology convergence or cut/conformal equivalence. A matched transfer study shows that an O(1) containing-background-cell lookup exactly reproduces the prior nearest-center field at all tested conformal points, while reducing the 128×1024 reanalysis from 40.93 s to 1.90 s. The reoptimized compliance is 2.98968 at 65×57, 3.04844 at 129×113, and 3.10165 at 257×225. The 129×113 run uses 2,641 active cells and 2,761 state DoFs; it takes 30.47 s and peaks at 92,796 KiB. Relative to prolongated coarse physical density on the same refined meshes, reoptimization lowers compliance by 6.16% and 8.61% at 65×57 and 129×113. The 257×225 run uses 10,333 active cells and 10,570 state DoFs, takes 108.44 s, and peaks at 283,876 KiB RSS under a 4 GiB limit; compliance rises 1.75% from the prior optimized grid. Independent starts do not show convergence to a common optimum. The fixed-density cut ladder reaches compliance 3.37573 at 257×225 with a 1.20% final relative shift; remaining difference to the conformal result includes analytic-versus-sampled geometry and flux discretization. See the [transfer comparison](../docs/assets/data/implicit-heat-density-transfer/README.md), [fixed-density refinement archive](../docs/assets/data/implicit-heat-cut-refinement/README.md), and [reoptimized refinement results](../docs/assets/data/implicit-heat-nand-refinement/README.md).

Build serially and run:

```sh
cmake --build build/repo-serial --target implicit_heat_nested_nand --parallel 1
build/repo-serial/implicit_heat_nested_nand OUTPUT_DIRECTORY
```

The benchmark source is [`implicit_heat_nested_nand.cc`](implicit_heat_nested_nand.cc); the optimizer API is in [`ImplicitHeatNested2D.cc`](../Models/ImplicitHeatNested2D.cc). The 128×1024 conformal solve is one fixed-density reanalysis; it does not restart or advance the stopped production SAND optimizer.
