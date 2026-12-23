# Stress bracket replay and graph coloring

This control compares the two conservative stress brackets on CUDA under
identical one-thread, 4 GiB and 300 s per-case limits. The 20×20 case uses
the assembled direct state/adjoint solver; the 20×20×2 case uses the
portable CUDA CG-Jacobi operator. Both use conservative log-sum-exp KS.
Each process was run alone. A common first run supplied an identical
baseline; a colored repeat was then compared with it.

`TOPD2_ELASTICITY_COLORING=0` (the default) uses deal.II's atomic scatter.
`TOPD2_ELASTICITY_COLORING=1` opts into graph coloring and ordered cell
scatter in the portable elasticity operator. Invalid values are rejected.
The option changes only ordering, not the discrete operator.

## Results

| Grid and updates | Common first run | Colored repeat | Colored repeatable | Uncolored repeatable | Max common→colored density gap |
|---|---|---|---|---|---:|
| 20×20, 100 | 2.68 s | 2.53 s | yes | yes | 0 |
| 20×20×2, 40 | 45.66 s | 70.73 s | yes | no (0.003225) | 0.002505 |

The colored repeat reproduced both histories and density CSVs byte for
byte. The common-mode 20×20×2 repeat differed by 0.003225 in density and
50.97 in compliance history. The two colored 3D completes used 70.73 and
70.82 s; this shared-machine single-run timing is not a speed guarantee.
The common 3D run's independent sampled maximum was 173.28559 versus
173.34017 for the colored run, both below the 174.23949 bound. The 2D
case matched at 31.61822 under the 32.71891 bound.

## Reproduction

From the repository root, in the single-thread environment described in
[the replay protocol](mma-dual-replay.md):

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
for mode in 0 1; do
  export TOPD2_ELASTICITY_COLORING=$mode
  build/reference-venv/bin/python benchmarks/replay_mma_brackets.py \
    /tmp/colored-brackets-$mode cuda
done
```

The archived [summary](../docs/assets/data/bracket-coloring-replay-20261223/summary.json),
CSV pairs, optimization summaries, independent audits, and complete run
archive are in [bracket-coloring-replay-20261223](../docs/assets/data/bracket-coloring-replay-20261223/).
The focused `l_bracket_stress_3d`, `l_bracket_stress_3d_optimization`,
`l_bracket_stress_3d_case`, `l_bracket_stress_3d_pilot`, principal-stress,
and Gmsh stress checks passed on both builds with coloring enabled.

This is fixed-budget replay evidence, not convergence, feasibility of
thresholded solids, or cross-platform determinism.
