# Third 3D Q1 fixed-density refinement rung

## Scope

This adds a 32×32×32 Q1 rung to the existing fixed-density 3D cube references for elasticity and heat. The 10³ and 16³ rows remain the matched direct and matrix-free/Q1-Q2 comparisons in the [two-rung report](3d-q1-q2-fixed-density.md). These new 32³ cases use the same geometry, load patch, source, uniform density 0.4, and material data, with matrix-free `CGJacobi` on CPU Serial. They perform zero optimization updates and are discretization checks, not optimized topologies or convergence certificates.

## Results

| Physics | Grid | Analysis DoFs | Response | CG iterations | True residual | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Elasticity compliance | 32³ | 107,811 | 2.379145774 | 443 | 9.48e−11 | 65.89 s | 128,712 KiB |
| Thermal compliance | 32³ | 35,937 | 5.132006177 | 32 | 1.61e−13 | 1.80 s | 126,448 KiB |

The previous Q1 values were 2.288085100 and 2.341955574 for elasticity at 10³ and 16³, and 5.120426266 and 5.128246466 for heat. Successive response changes decrease from 2.354% to 1.588% for elasticity and from 0.153% to 0.073% for heat. This trend is evidence from the sampled rungs, not a proof of asymptotic convergence. The original paired Q2 data still ends at its 16³-equivalent cube rung.

Both 32³ solves stayed below 130,000 KiB peak RSS under a 4 GiB process cap. Direct assembled solves were rejected by the existing 8,192-cell preflight limit; the 32³ rung therefore extends the iterative path only. Direct references remain available at the smaller rungs.

## Reproduction and archive

Run each case sequentially from the repository root:

```sh
ulimit -v 4194304
python3 tools/topd2.py run cases/elasticity-3d-q1-32cube-matrix-free-fixed-reference.json \
  --executable build/repo-serial/topd2 --backend serial
python3 tools/topd2.py run cases/heat-3d-q1-32cube-matrix-free-fixed-reference.json \
  --executable build/repo-serial/topd2 --backend serial
```

The input cases are also archived alongside the resolved settings, response histories, linear-solver traces, timing records, and GNU time reports under [`docs/assets/data/3d-q1-32cube-refinement/`](../docs/assets/data/3d-q1-32cube-refinement/).
