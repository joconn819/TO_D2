# L-bracket optimized stress peaks

The [independent audit](../docs/assets/data/l-bracket-optimized-peaks-20261216/audit.json)
reassembles each saved density field and samples von Mises stress at Q1
Gauss points in the specified stress region. It checks the native final
compliance and KS response, and checks feasibility and residuals across
the saved histories.

| Case | KS value | Sampled peak | Bound | Peak / bound |
| --- | ---: | ---: | ---: | ---: |
| 2D 20² normalized | 32.7180 | 34.6552 | 32.7189 | 1.0592 |
| 2D 40² normalized | 32.7182 | 35.1323 | 32.7189 | 1.0738 |
| 3D 20²×2 normalized | 174.2252 | 177.3786 | 174.2395 | 1.0180 |
| 3D 40²×4 normalized | 174.2358 | 177.8414 | 174.2395 | 1.0207 |
| 2D 20² conservative | 32.7046 | 31.3959 | 32.7189 | 0.9596 |
| 3D 20²×2 conservative | 174.1586 | 173.0912 | 174.2395 | 0.9934 |

Normalized log-mean-exp can fall below the sampled maximum. The
conservative log-sum-exp bounds it from above; its value changes with
the number of samples. The two new conservative cases use the same
physical bounds as their normalized counterparts and complete 100
updates at the iteration limit. They demonstrate sampled feasibility
for these meshes, not optimizer convergence or a bound on continuous
stress. The sampling region excludes the specified support and load
neighborhoods. Realized-solid stress requires separate reanalysis.

The [case archives](../docs/assets/data/l-bracket-optimized-peaks-20261216/)
include histories, densities, resolved inputs and resource traces.
The executable SHA-256 was
`7edc6224d2b0da2c0efa8da9c0863b79699750bd6486d0f6bda8b44cce88bd98`.
Runs used one thread, a 4 GiB address-space cap and a 600 s timeout.
Use `benchmarks/l_bracket_optimized_peak_audit.py` with repeated
`--case DIRECTORY N NZ` arguments; use NZ=0 for 2D. The audit requires
NumPy and SciPy.
