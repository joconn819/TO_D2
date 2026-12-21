# 3D L-bracket principal-stress pilots

The bounded true-notch 20×20×2 Q1 bracket now supports a KS upper
constraint on the maximum principal stress and a KS lower constraint on the
minimum principal stress. Both minimize compliance with a volume constraint.
Stress is evaluated at the existing regional Gauss samples using the
SIMP-scaled constitutive tensor. The signed minimum uses
`-KS(-lambda_min)`. Conservative KS bounds the maximum from above and
the minimum from below. The volume-normalized log-mean-exp form used by the
pilots does not provide that guarantee.

The local derivative uses the selected eigenprojector. At repeated
eigenvalues it averages the projector over the tied eigenspace. This is a
subgradient convention and does not establish differentiability at a tie.
The state adjoint and explicit stiffness derivative are both included.

Independent NumPy eigensolves and Q1 assembly check the response and
directional derivative. Serial assembled and CUDA portable runs also
reanalyse the final density independently. The two-update pilots are wiring
checks. Their bounds influence the accepted updates. They do not establish
convergence or a qualified peak stress.

| Selection | Initial compliance | Final compliance | Bound | Final normalized KS |
|---|---:|---:|---:|---:|
| Maximum principal | 8335.10 | 7279.79 | ≤148 | 147.51 |
| Minimum principal | 8335.10 | 6949.11 | ≥−125.5 | −125.28 |

The sampled extremes are 150.68 and −128.30. Both exceed the respective
allowables in magnitude. The normalized constraints therefore do not certify
the sampled extremes.

Reproduce with the reference environment and a built application

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_l_bracket_principal_optimization.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/bracket-principal
```

The CUDA version adds `--backend cuda` and uses the CUDA build.
The [archived checks](../docs/assets/data/l-bracket-principal-optimization-20261221/)
include density fields, histories and independent response errors.
The [fixed-solid refinement report](l-bracket-principal-stress.md) discusses
the unresolved peak-stress dependence on refinement.
