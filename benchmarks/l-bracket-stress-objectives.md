# 3D L-bracket stress objectives

The bounded 3D bracket pilot now accepts von Mises and maximum-principal
stress minimization, and minimum-principal stress maximization. The volume
bound remains shared. Minimum principal uses the negative of the signed
response as the minimization objective. The line search requires a feasible
volume and a nonincreasing signed objective.

The examples use volume-normalized log-mean-exp and two MMA updates. The
normalized values do not bound the sampled extremes. These runs demonstrate
objective wiring and independent response agreement. They do not establish
convergence or stress qualification.

The imported 2D plane-stress bracket supports the same choices. Its
normalized volume constraint uses the constrained MMA subproblem. The first
single-volume trial stalled at the volume boundary, so the pilot uses the
normalized formulation with a feasible descent line search.

| Objective | Initial KS | Final KS | Final compliance |
|---|---:|---:|---:|
| Von Mises | 145.20 | 131.03 | 8218.92 |
| Maximum principal | 147.44 | 123.44 | 8396.40 |
| Minimum principal | −125.09 | −98.09 | 7717.86 |

| 2D objective | Initial KS | Final KS | Final compliance |
|---|---:|---:|---:|
| Von Mises | 27.27 | 25.53 | 1539.80 |
| Maximum principal | 27.55 | 20.88 | 1803.39 |
| Minimum principal | −23.20 | −16.56 | 1432.01 |

Serial and CUDA final densities pass independent Q1 reanalysis. Reproduce with

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_l_bracket_stress_objectives.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/bracket-objectives
```

Add `--backend cuda` and use the CUDA build for the portable run.
The [archived checks](../docs/assets/data/l-bracket-stress-objectives-20261221/)
include the density fields and histories.

For 2D, run

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_l_bracket_principal_2d.py \
  --objectives --executable build/repo-serial/projection-bin/topd2 --output /tmp/bracket-objectives-2d
```

The [2D archives](../docs/assets/data/l-bracket-stress-objectives-2d-20261221/)
include independent checks on both backends.
