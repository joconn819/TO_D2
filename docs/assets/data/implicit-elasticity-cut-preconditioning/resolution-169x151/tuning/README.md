# 169×151 local SSOR tuning

The 36-case fixed-density grid varies `γ={0.5,0.625,0.75}` and `ω={1.6,1.7,1.8,1.85}` over all three placements. The common minimum is 56 iterations at `γ=0.625, ω=1.8`. p1 also reaches 56 at `ω=1.85`, with no solve-time benefit; the shared 1.8 choice remains faster on p0 and p2. All cases use `solver_options.maximum_iterations=10000` and `relative_tolerance=1e−12`. Every case has nonempty cut quadrature and normalized residual below `1.59e−12`.

- `cases/`: 36 replay inputs.
- `iteration-sweep.json`: measured solver results.
- `best-settings.json`: best tested result by placement.

The selected setting stays `γ=0.625, ω=1.8` at this resolution. See the parent [resolution report](../README.md).
