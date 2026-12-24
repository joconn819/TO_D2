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

## Forty-update trajectory screen

The [maximum](../cases/l-bracket-3d-maximum-principal-40.json) and
[minimum](../cases/l-bracket-3d-minimum-principal-40.json) cases use the
same 20×20×2 geometry, bounds and normalized KS as the two-update pilot.
All four runs reached the 40-update cap. Independent final Q1 reassembly
matches compliance and KS within 2e−12 relative. State and normalized
constraint history gates pass at the configured 1e−6 constraint tolerance.

| Response | Serial compliance | CUDA compliance | Serial sampled extreme | CUDA sampled extreme |
| --- | ---: | ---: | ---: | ---: |
| Maximum principal | 5788.85 | 5873.32 | 151.28 | 151.25 |
| Minimum principal | 5936.01 | 5670.25 | −128.63 | −129.11 |

The maximum-principal bound is 148 and the minimum-principal bound is
−125.5. Normalized KS does not bound the sampled extreme. Both trajectories
fail the 1e−6 backend parity gate at 40 updates. Maximum scaled compliance
history gaps are 1.47% and 4.48%, with maximum density differences 0.00453
and 0.01501. These runs do not establish the cause of trajectory divergence
or optimizer convergence. The two-update parity result remains valid.

The [archive](../docs/assets/data/bracket-principal-40-20261224/) includes
histories, density fields, resolved cases, independent audits and resource
traces. Each run had a 300-second cap, one thread and a 4 GiB address-space
cap. PDE solves remain host-side.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 TOPD2_ELASTICITY_COLORING=1
for mode in maximum minimum; do
  for backend in serial cuda; do
    python3 tools/topd2.py run "cases/l-bracket-3d-$mode-principal-40.json" \
      --executable "BUILD_$backend/topd2" --backend "$backend" \
      --output-dir "OUT/$mode-$backend" --no-realization
  done
done
python3 benchmarks/audit_bracket_principal_40.py OUT
```

Add `--require-parity` to make the trajectory mismatch fail the command.

### Maximum-principal repeat

A second run of each maximum-principal backend reproduced its own
history and density exactly with coloring enabled. The first cross-backend
compliance gap above 1e−6 occurs at update 9. This establishes repeatability
for these two runs per backend, while the backend trajectories still differ.
The cause of the divergence remains unverified.

The [repeat archive](../docs/assets/data/bracket-principal-repeat-20261224/)
and comparison can be checked with

```sh
python3 benchmarks/compare_bracket_principal_repeats.py ORIGINAL REPEAT
```
