# Nested cut-heat optimization at 65×57

This case samples the archived 33×29 bilinear level-set interpolant at a 2×
nested grid. It retains the represented zero contour, starts uniformly at
volume 0.40, and uses the same physical filter radius (0.16), SIMP law, move
limit, and design-change tolerance as the base pilot.

The run reaches the five-update `1e−3` design-change stop after 255 updates.
It has 686 active design cells and 747 state DoFs; final compliance is
2.98967593045 at volume 0.4000000000000008. The residual and heat-balance
errors are 2.36e−14 and 4.20e−14. It took 5.32 s and peaked at 71,944 KiB RSS
under a 4 GiB process limit.

The archive includes the case, resolved settings, level-set samples, complete
history, final design and physical density, result JSON, standard output, and
resource records. This is an independent uniform-start optimization; no
coarse optimizer state was transferred. See the [mesh refinement report](../../../../benchmarks/implicit-heat-nested-mesh-refinement.md).
