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

## Longer runs and a descent check

The previous text reversed the optimizer labels. Both archived CSVs and
the new 20th rows give **11.54777 for OC** and **9.14738 for MMA**, from
31.44435. At that update the gray fractions are 0.70486 and 0.75.

| Optimizer | Stop | Final upper / lower compliance | Largest compliance after a trial |
|---|---|---:|---:|
| OC | 500 updates, final change 0.2 | 8.03851 / 8.09248 | 8.07357 |
| MMA | 124 updates, change 0.00870 | 8.16116 / 8.09127 | 8.12011 |

The 24 × 12 tests use the original move limit 0.2, a 500-update cap
and a 0.01 change threshold. OC never got below 0.12424 change.
MMA passed the stopping criterion on both backends. The exported fields
admit a decrease in the maximum compliance in both cases, leaving
stationarity unverified. Keep the original OC run stopped at its cap.

The [independent diagnostic](worst_case_convergence.py) reassembles both
load responses and their density gradients. A linear program minimizes
the maximum of the two affine models over raw cell variables in [0.001, 1]
at filtered volume ≤40%. Interpolating one eighth of the way toward this
filtered trial design lowers the true worst compliance in independent Q1
solves. This check uses Float32 VTU densities, with a volume tolerance of
1e−9. The independent final per-load discrepancies stay below 3.44e−8
relative, and all native true residuals are below 1e−9. The diagnostic
does not modify the optimizer or its reported final design.

[Results and histories](../docs/assets/data/worst-case-convergence-20261222/audit.json)
can be checked from the repository root with

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/worst_case_convergence.py docs/assets/data/worst-case-convergence-20261222
```

To rerun a case, use the corresponding `OC` or `MMA` subdirectory and
pass its `case.json` to `tools/topd2.py run` with the matching backend.
