# Worst-case elasticity on a 2D cantilever

The generated Q1 NAND cantilever accepts `load.aggregation=worst_case`
with at least two declared loads, OC or MMA, and no response constraints,
domain regions or checkpoints. The objective is the maximum of the raw
compliances. Declared weights remain validated and reported but do not scale
the maximum. The first declared load wins an exact tie. At a tie the chosen
gradient is one valid subgradient. The shared design volume is constrained
once.

The [verification script](worst_case_elasticity_2d.py) independently assembles
plane-strain Q1 stiffness, solves each load, differentiates SIMP compliance,
applies the density-filter transpose, and predicts the first OC update.
Upper and lower winners, duplicate loads and a weighted control run on
Serial and CUDA. The maximum density discrepancy is 3.0e−8, including
VTU float precision. Directional finite differences agree within 2.1e−8
relative and volume errors are below 3e−16. Duplicate loads exercise an
exact tie with identical gradients. The strict greater-than comparison in
the implementation retains the first load.

Run with the reference environment and both built executables

```bash
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/worst_case_elasticity_2d.py \
  --serial build/repo-serial/projection-bin/topd2 \
  --cuda build/repo-cuda/projection-bin/topd2
```

[Measured checks](../docs/assets/data/worst-case-elasticity-20261221/checks.json)
are one-update integration evidence. They do not establish convergence of the
nonsmooth objective. The example case permits longer experiments.

A separate 20-update screen on both backends ends at 9.14738 with OC
and 11.5478 with MMA, from 31.4443. Both retain volume 0.4. The backend
history comparisons pass. Gray fractions remain 0.75 and 0.704861,
respectively. These runs stop at the iteration limit.
