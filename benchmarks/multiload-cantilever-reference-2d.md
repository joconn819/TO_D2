# Two-load 2D cantilever: clipped traction and mesh refinement

## Classification

This is a **literature-inspired adaptation**, not a reproduction. Published
multi-load cantilever examples motivate the separately solved, weighted
compliance formulation, but use different domains and load locations. TO_D2
uses two downward tractions on the right edge of a 2.0 by 1.0 rectangular
cantilever.

## Frozen problem definition

Both cases use plane-strain Q1 elasticity, a fully clamped left edge, Young's
modulus 1, Poisson ratio 0.3, SIMP with exponent 3 and stiffness floor 0.001,
40% target volume, and the same **physical** density-filter radius 0.15. The
two unit downward tractions have equal weight and are centered at normalized
heights 0.75 and 0.25. Each patch is 20% of the right edge, so the resultant
for each load case is exactly −0.2.

The application integrates the clipped part of each boundary face. The
independent NumPy/SciPy Q1 reference now independently integrates the same
partial boundary segments and checks each prescribed force resultant before
comparing individual and weighted responses. This matters on 24×12, where the
patch boundaries cut cell rows. The earlier archived result selected whole
rows (resultant −1/6) and matched the older application output; those files and
the response numbers have been replaced by runs from the clipped-traction
implementation.

| Grid | Solver path | Updates / stop | TO_D2 weighted response | Independent response | Relative difference |
|---|---|---:|---:|---:|---:|
| 24×12 | Assembled CG-Jacobi | 20 / iteration cap | 21.83635179 → 6.06730090 | 21.83635179 → 6.06730093 | 2.03e−13 initial / 5.13e−9 final |
| 120×60 | Native CPU matrix-free CG-Jacobi | 129 / change ≤ 0.01 | 22.05428342 → 5.81219520 | 22.05428342 → 5.81219520 | 1.83e−11 initial / 3.82e−10 final |

The 120×60 mesh resolves each patch as exactly 12 edge rows. Its final
independent per-load compliances are 5.81219520094 and 5.81219520091; the
reference's maximum relative free residual is 4.99e−12, and the relative
vertical support-force imbalance is 1.63e−14. The decoded Float32 density has
mean 0.40000000004. The 129th update stops because the maximum design change
is 0.00847, below the configured 0.01 tolerance; it does not hit the 500-update
cap.

The one-thread 120×60 run took 144.71 s wall time and peaked at 108,508 KiB
(106.0 MiB) RSS under a 4 GiB process cap. The finite-element state solves
remain CPU-side. The result is a mesh-refined, independently checked
optimization adaptation; the difference from the 24×12 response is not a
topology-convergence claim because both the design discretization and its
discrete filter neighborhood change.

## Reproduce

Install the reference dependencies with
`python3 -m pip install -r benchmarks/reference-requirements.txt`. Run the
refined optimization and collect process/resource data with one CPU thread:

```sh
python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  env OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
      OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 tools/scale_runner.py run \
    cases/elasticity-two-load-cantilever-120x60.json \
    --executable build/repo-serial/topd2 \
    --run-id multiload-120x60-cg-jacobi-mf --tier large_cpu \
    --output-dir build/academic-runs \
    --manifest-output build/academic-runs/multiload-120x60-cg-jacobi-mf.manifest.json
```

Run the independent initial and optimized-field comparisons:

```sh
python3 benchmarks/multiload_cantilever_reference.py \
  cases/elasticity-two-load-cantilever-120x60.json \
  --optimization-summary PATH_TO_RUN.optimization.json --phase initial
python3 benchmarks/multiload_cantilever_reference.py \
  cases/elasticity-two-load-cantilever-120x60.json \
  --density-field PATH_TO_RUN.vtu \
  --optimization-summary PATH_TO_RUN.optimization.json --phase final
```

The refined input, scale manifest, solve history, timing/resource log,
resolved settings, density VTU/SVG, and independent references are archived in
[`docs/assets/data/multiload-cantilever-120x60/`](../docs/assets/data/multiload-cantilever-120x60/).
The corrected 24×12 artifacts are in
[`docs/assets/data/multiload-cantilever-2d/`](../docs/assets/data/multiload-cantilever-2d/).
