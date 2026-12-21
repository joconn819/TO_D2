# 2D L-bracket principal-stress constraints

The imported 20×20 true-notch plane-stress bracket supports a maximum-principal
upper bound and a minimum-principal lower bound. The out-of-plane principal
stress is zero. The lower constraint uses `-KS(-lambda_min)` and its signed
adjoint. The existing density filter and SIMP chain are included.

The two-update MMA pilots use volume-normalized log-mean-exp. Independent Q1
reanalysis checks both final designs on Serial and CUDA. Native directional
differences and the independent uniform responses also pass.

| Selection | Initial compliance | Final compliance | Bound | Normalized KS | Sampled extreme |
|---|---:|---:|---:|---:|---:|
| Maximum | 1678.03 | 1166.52 | ≤27.7 | 27.49 | 30.20 |
| Minimum | 1678.03 | 1158.43 | ≥−23.4 | −23.07 | −25.47 |

The sampled extremes exceed the allowables. Normalized log-mean-exp does not
bound the extreme. These short runs establish response wiring and derivative
checks, with convergence and refined stress qualification still open.

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_l_bracket_principal_2d.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/bracket-principal-2d
```

Add `--backend cuda` and use the CUDA build for the portable run.
The [archived results](../docs/assets/data/l-bracket-principal-2d-20261221/)
contain histories, densities, cell centers and verification metrics.
