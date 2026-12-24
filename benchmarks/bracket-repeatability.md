# Repeatability of the 2D and 3D stress brackets

These are two runs per configuration on one RTX 4060 Laptop GPU
(8188 MiB), with one software stack, a 4 GiB host limit and a 300 s
timeout per case. The 20×20 plane-stress case uses the assembled direct
state solver with a CUDA design update. The 20×20×2 solid uses portable
CUDA CG-Jacobi state and adjoint solves with a Serial design update.
The cases have different loads per unit thickness and different stress
limits. Compare each with its own bound. Both use a conservative KS
inequality on the specified Gauss-point region.

## Where differences entered

The [earlier runs](mma-dual-replay.md) varied in density by up to
1.72e−6 in 2D and 6.41e−3 in 3D. In the first control, enabling
deal.II graph coloring on the portable elasticity operator made both
3D histories and fields byte-identical. The assembled 2D case still
varied by 6.75e−6. Coloring is opt-in through
`TOPD2_ELASTICITY_COLORING=1`. The default remains atomic scatter.
The two colored 3D runs took 72.72 and 74.82 s. A previous uncolored
run took 49.07 s. These shared-machine measurements do not establish
an isolated performance ratio.

The point filter originally used atomic additions into the transpose
output. Each output now gathers its incoming contributions in ascending
cell order. The radial support graph is symmetric. The normalized weights
need not be symmetric, so the gather reads the reverse edge's actual
weight. One additional integer per edge costs at most 40 MB in the
default ten-million-entry graph. The identity path needs no graph.
Serial and CUDA adjoint tests include unequal cell measures.

## Reproduction

Run in the single-thread environment from [the replay protocol](mma-dual-replay.md).

```sh
export TOPD2_ELASTICITY_COLORING=1
for i in 1 2; do
  build/reference-venv/bin/python benchmarks/replay_mma_brackets.py /tmp/ordered-$i cuda
done
build/reference-venv/bin/python benchmarks/replay_mma_brackets.py \
  /tmp/ordered-2 cuda --compare-before /tmp/ordered-1
```

The replay checks byte equality of both CSV pairs and reconstructs
the final stress and compliance with an independent finite element solve.
This is a fixed-budget same-machine test. It does not establish convergence,
cross-platform reproducibility or feasibility after thresholding.

The 3D optimization now retains its mesh and portable operator across
evaluations. On a two-update colored CUDA profile, setup calls fell from
three to one. Setup host-to-device traffic fell from 1,435,008 to
478,336 bytes. The remaining state and adjoint transfers persist.
Both builds passed the focused bracket tests, including repeated evaluation
after a density change. With coloring enabled, the fixed-order filter and
operator gave byte-identical 2D and 3D histories and densities in two runs.
