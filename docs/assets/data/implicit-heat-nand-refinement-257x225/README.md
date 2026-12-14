# Nested cut-heat optimization at 257×225

This case samples the archived 33×29 bilinear level-set interpolant at an 8×
nested grid, retaining its represented zero contour. It starts uniformly at
volume 0.40 and uses the same physical filter radius (0.16), SIMP law, move
limit, and design-change tolerance as the base pilot.

The run reaches the five-update `1e−3` design-change stop after 493 updates.
It has 10,333 active design cells and 10,570 state DoFs; final compliance is
3.10164600923 at volume 0.399999999999993. The residual and heat-balance
errors are 4.88e−15 and 4.28e−13. It took 108.44 s and peaked at 283,876 KiB
RSS under a 4 GiB process limit.

The archive includes the case, resolved settings, level-set samples, complete
history, final design and physical density, result JSON, standard output, and
resource records. This is an independent uniform-start optimization; no
coarse optimizer state was transferred. See the [mesh refinement report](../../../../benchmarks/implicit-heat-nested-mesh-refinement.md).
