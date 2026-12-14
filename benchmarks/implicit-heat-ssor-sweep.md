# SSOR relaxation sweep on sampled cut heat systems

This fixed-density experiment varies SSOR relaxation across the twelve sampled-ellipse cases at 64×64, 96×96, 128×128, and 192×192. Only `implicit_heat_reference.ssor_omega` changes. Density (0.65), source (4), Nitsche penalty (10), ghost penalty (0.5), CG tolerance, geometry, and mesh stay fixed. All cases ran on Serial with zero optimizer updates.

| Background grid | Max CG at ω=0.8 | 1.0 | 1.2 | 1.4 | 1.6 | Min cut fraction | Max true residual | Max heat-balance error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64×64 | 47 | 40 | 35 | 33 | 36 | 5.08e−5 | 2.03e−14 | 5.68e−14 |
| 96×96 | 65 | 54 | 47 | 41 | 39 | 9.999e−5 | 2.23e−14 | 7.07e−14 |
| 128×128 | 83 | 69 | 58 | 50 | 45 | 1.095e−5 | 1.19e−14 | 1.31e−13 |
| 192×192 | 119 | 100 | 84 | 70 | 58 | 5.481e−6 | 7.92e−15 | 2.79e−13 |

The ω=1.4 setting reduces the maximum CG count by 6–17% against 1.2 over this mesh ladder, while keeping the same compliance response and small true residuals. At ω=1.6, fine-grid iteration counts fall further, but the 64×64 maximum rises from 35 to 36. The sampled fixed-density solver now defaults to 1.4 as a compromise across these four grids; the historical 64–192 archive pins ω=1.2 for exact replay.

End-to-end process timings include Python and process startup. Average times at ω=1.2 versus 1.4 are 0.277/0.272 s (64×64), 0.295/0.295 s (96×96), 0.324/0.318 s (128×128), and 0.404/0.403 s (192×192). These differences are too small to support a runtime speedup claim. The evidence supports fewer Krylov iterations for this heat operator, not a general ranking and not a change to the SAND KKT preconditioner.

All sixty case inputs and responses are archived in [`docs/assets/data/implicit-heat-ssor-sweep/`](../docs/assets/data/implicit-heat-ssor-sweep/). Replay any case with the archive README command. The matched Jacobi comparison found much lower setup cost but 3.2–4.1× more iterations at the worst placement, with no consistent end-to-end time advantage; see [the family comparison](implicit-heat-preconditioner-comparison.md).
