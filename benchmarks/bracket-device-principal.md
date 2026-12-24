# Portable principal-stress responses

The 3D bracket now evaluates maximum and minimum principal stresses and
their adjoint projectors on the execution space. The scaled Jacobi
eigensystem shares the host implementation, including its averaged
projector for repeated eigenvalues. The minimum response is negated for
the KS maximum reduction and restored to a lower bound at the interface.

The Serial and CUDA builds pass the bracket optimization, stress and
principal-stress CTests. Device eigensystem tests cover mixed signs and
repeated eigenvalues. Two-update portable runs agree with Serial within
1e−6 scaled history tolerance. The [comparison](../docs/assets/data/bracket-principal-20261224/comparison.json)
records the observed gaps.

The [maximum](../docs/assets/data/bracket-principal-20261224/maximum-profile.json)
and [minimum](../docs/assets/data/bracket-principal-20261224/minimum-profile.json)
CUDA profiles record zero solve D2H bytes and a single mask upload per
optimization. The maximum run made four evaluations due to backtracking.
Cell energy and weighted stress values still return to the host. The
profiler excludes scalar and implicit runtime transfers.

```sh
build/reference-venv/bin/python benchmarks/check_bracket_principal_device.py \
  build/repo-serial/projection-bin/topd2 build/repo-cuda/projection-bin/topd2 /tmp/principal-check
```
