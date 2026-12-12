# Third 3D Q1 fixed-density refinement rung

## Scope

This adds a 32×32×32 Q1 rung and a matched equal-global-DoF Q2 16×16×16 rung to the fixed-density 3D cube references for elasticity and heat. The 10³ and 16³ rows remain the direct and matrix-free/Q1-Q2 comparisons in the [two-rung report](3d-q1-q2-fixed-density.md). The 32³ Q1 / 16³ Q2 pairs use the same geometry, load patch, source, uniform density 0.4, and material data, with matrix-free `CGJacobi` on CPU Serial. They perform zero optimization updates and are discretization checks, not optimized topologies or convergence certificates.

## Results

| Physics | Grid | Analysis DoFs | Response | CG iterations | True residual | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Elasticity compliance | 32³ | 107,811 | 2.379145774 | 443 | 9.48e−11 | 65.89 s | 128,712 KiB |
| Thermal compliance | 32³ | 35,937 | 5.132006177 | 32 | 1.61e−13 | 1.80 s | 126,448 KiB |

The previous Q1 values were 2.288085100 and 2.341955574 for elasticity at 10³ and 16³, and 5.120426266 and 5.128246466 for heat. Successive response changes decrease from 2.354% to 1.588% for elasticity and from 0.153% to 0.073% for heat. This trend is evidence from the sampled rungs, not a proof of asymptotic convergence.

Both 32³ solves stayed below 130,000 KiB peak RSS under a 4 GiB process cap. Direct assembled solves were rejected by the existing 8,192-cell preflight limit; the 32³ rung therefore extends the iterative path only. Direct references remain available at the smaller rungs.

## Equal-DoF Q2 comparison at the 32³ scale

Q2 16×16×16 has the same global DoF count as Q1 32×32×32 for these tensor-product problems. Both use matrix-free `CGJacobi`, one CPU thread, density 0.4, the same physical domain and load/source data, and a 1e−10 relative solver tolerance.

| Physics | Order / cells | Global DoFs | Response | CG iterations | True residual | Wall time | Peak RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Thermal compliance | Q1 · 32³ | 35,937 | 5.132006177 | 32 | 1.61e−13 | 1.80 s | 126,448 KiB |
| Thermal compliance | Q2 · 16³ | 35,937 | 5.133259414 | 52 | 8.00e−11 | 2.38 s | 73,784 KiB |
| Elasticity compliance | Q1 · 32³ | 107,811 | 2.379145774 | 443 | 9.48e−11 | 65.89 s | 128,712 KiB |
| Elasticity compliance | Q2 · 16³ | 107,811 | 2.392177144 | 557 | 9.44e−11 | 115.60 s | 74,816 KiB |

At equal global DoFs, Q2 responses are 0.0244% higher for heat and 0.5477% higher for elasticity. These are response differences between two approximation spaces, not error estimates against an exact solution. Q2 elasticity takes longer in this implementation while using less host RSS; that observation is limited to this CPU and these cases. The [comparison summary](../docs/assets/data/3d-q1-32cube-refinement/q1-q2-32cube-summary.json) is generated and checked by `benchmarks/verify_3d_q1_q2_32cube.py`; a [response-difference plot](../docs/assets/data/3d-q1-32cube-refinement/q1-q2-32cube-response-difference.png) is rendered by `benchmarks/plot_3d_q1_q2_32cube.py`.

## Reproduction and archive

Run each case sequentially from the repository root:

```sh
ulimit -v 4194304
python3 tools/topd2.py run cases/elasticity-3d-q1-32cube-matrix-free-fixed-reference.json \
  --executable build/repo-serial/topd2 --backend serial
python3 tools/topd2.py run cases/heat-3d-q1-32cube-matrix-free-fixed-reference.json \
  --executable build/repo-serial/topd2 --backend serial
python3 tools/topd2.py run cases/heat-3d-q2-16cube-matrix-free-fixed-reference.json \
  --executable build/repo-serial/topd2 --backend serial
python3 tools/topd2.py run cases/elasticity-3d-q2-16cube-matrix-free-fixed-reference.json \
  --executable build/repo-serial/topd2 --backend serial
```

Run the cases sequentially under a 4 GiB address-space cap. Rebuild the Q1/Q2 summary with `python3 benchmarks/verify_3d_q1_q2_32cube.py`. The input cases are also archived alongside the resolved settings, response histories, linear-solver traces, timing records, and GNU time reports under [`docs/assets/data/3d-q1-32cube-refinement/`](../docs/assets/data/3d-q1-32cube-refinement/).
