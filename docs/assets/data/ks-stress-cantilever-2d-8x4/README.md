# KS stress-constrained cantilever · 8×4 coarse run

This Q1 plane-strain 2D cantilever minimizes compliance subject to a quadrature-sampled KS maximum von Mises stress bound. The KS parameter is 12, with an upper bound and scale of 2.5. The design has 32 cells and uses MMA.

After eight updates, compliance falls from 20.470843 to 9.336665. The KS stress rises from 1.706337 to 2.499015, leaving a normalized final constraint residual of −3.94×10⁻⁴; final volume is 0.399952 against a 0.40 target. The optimizer stops at the update limit. The summary reports that total design sensitivity is available, but this run does not independently verify gradient accuracy. Treat it as a small coarse integration example, not a converged result or gradient-validation study.

The Serial process ran under a 1 GiB virtual-memory cap. GNU `time -v` reports 65,524 KiB peak RSS, 0.19 s elapsed, and no swaps. The `serial/` directory contains the case, resolved settings, response and optimizer summaries, density field, history, solver trace, timing output, and resource log.
