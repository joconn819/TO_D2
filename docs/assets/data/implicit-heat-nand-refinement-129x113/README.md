# Nested cut-heat optimization at 129×113

This case samples the archived 33×29 bilinear level-set interpolant at a 4×
nested grid. It retains the represented zero contour, starts uniformly at
volume 0.40, and uses the same physical filter radius (0.16), SIMP law, move
limit, and design-change tolerance as the base pilot.

The run reaches the five-update `1e−3` design-change stop after 520 updates.
It has 2,641 active design cells and 2,761 state DoFs; final compliance is
3.04844136273 at volume 0.4000000000000005. The residual and heat-balance
errors are 1.12e−14 and 1.92e−13. It took 30.47 s and peaked at 92,796 KiB RSS
under a 4 GiB process limit.

The archive includes the case, resolved settings, level-set samples, complete
history, final design and physical density, result JSON, standard output, and
resource records. This is an independent uniform-start optimization; no
coarse optimizer state was transferred. See the [mesh refinement report](../../../../benchmarks/implicit-heat-nested-mesh-refinement.md).
