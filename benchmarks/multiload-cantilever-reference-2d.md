# Two-load 2D cantilever reference check

## Classification

This is a **literature-inspired adaptation**, not a reproduction. Published
multi-load cantilever examples motivate the separate-state weighted-compliance
formulation, but use different dimensions and load locations: one cited 3D
comparison applies downward and upward loads on separate upper/lower edges, and
a 2D study places its two downward loads at the right end and at an interior
position. TO_D2's current case applies two downward finite tractions at separate
patches on the right edge. See the [3D comparison study](https://link.springer.com/article/10.1007/s11831-021-09626-2)
and the [2D multi-load cantilever study](https://link.springer.com/article/10.1007/s00158-022-03424-5).

## Frozen integration case

The case uses a 2.0 by 1.0 rectangle, a 24 by 12 Q1 plane-strain mesh, a fully
clamped left edge, Young's modulus 1, Poisson ratio 0.3, SIMP with penalty 3,
minimum stiffness ratio 0.001, and target volume fraction 0.4. It minimizes the
equally weighted mean of two independently solved compliances. Each load has a
downward unit vertical traction on the right edge. The normalized patch centers
are y=0.75 and y=0.25, with requested width 0.2. At this mesh resolution the
cell-center patch selection includes two of twelve edge cells per load, so the
discrete loaded width is 1/6 of the edge. Refinement is needed before claiming
mesh-independent behavior.

## Independent fixed-density result

`multiload_cantilever_reference.py` assembles Q1 plane-strain elasticity with
2x2 Gauss quadrature in an independent NumPy/SciPy implementation, then solves
the two load cases separately. It compares a uniform initial density of 0.4
against the initial per-load and aggregate values in the saved TO_D2 run.

| Quantity | Independent reference | TO_D2 initial | Relative error |
| --- | ---: | ---: | ---: |
| Upper-edge compliance | 15.188042281829150 | 15.188042281831896 | 1.81e-13 |
| Lower-edge compliance | 15.188042281829176 | 15.188042281831908 | 1.80e-13 |
| Weighted mean compliance | 15.188042281829162 | 15.188042281831901 | 1.80e-13 |

The comparison used tolerance 2e-6; observed differences are near roundoff. The
archived reference output is
[`multiload-cantilever-reference-2d.json`](multiload-cantilever-reference-2d.json).
The archived case summary, optimization history, solve trace, and resolved
inputs are in [`benchmarks/data/multiload-cantilever-2d/`](data/multiload-cantilever-2d/).

Reproduce the independent check after installing
`benchmarks/reference-requirements.txt`:

```sh
python3 benchmarks/multiload_cantilever_reference.py \
  cases/elasticity-two-load-cantilever-2d.json \
  --optimization-summary benchmarks/data/multiload-cantilever-2d/run.json
```

## Optimization evidence and remaining work

The case's 20-update OC run reached objective 4.2121938464 and volume fraction
0.4, but hit the fixed iteration limit; it is not convergence evidence. CPU and
CUDA case tests pass, including the current load-response and output checks.
The existing multi-load gradient test also compares the aggregate gradient
against a directional finite difference on Serial and CUDA.

The fixed-density oracle verifies per-load and weighted objective assembly,
not the optimized density field. Next refine the load patches, extend the
independent solver to read the saved optimized field, and compare per-load
responses at a second mesh resolution before considering this case
academically qualified.
