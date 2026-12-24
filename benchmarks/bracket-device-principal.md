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

### Solver tolerance and fixed-field gradient

The 3D portable pilot now accepts `solver_options.relative_tolerance` and
`maximum_iterations` for state and adjoint CG. The default remains
1e−10 and 10000 iterations for this pilot. Tightening to 1e−12 on the
maximum-principal case did not remove the trajectory discrepancy. Both
screens first exceeded 1e−6 relative compliance difference at update 9.
At that update the tight-run difference was 0.00418.

At the same saved Serial physical field, the two portable builds agree
with independent Q1 reassembly. Relative gradient norm errors are
7.02e−10 and 6.18e−10 for stress, and below 7.5e−12 for compliance.
This checks a single fixed field. It does not locate the source of the
trajectory divergence.

The [diagnostic archive](../docs/assets/data/bracket-solver-tolerance-20261224/)
contains the tight histories, gradient arrays, comparison and audits.
Use the original 40-update archive for the fixed input field.

```sh
field=docs/assets/data/bracket-principal-40-20261224/maximum-serial/l-bracket-3d-maximum-principal-40.density.csv
for backend in serial cuda; do
  TOPD2_ELASTICITY_COLORING=1 BUILD_$backend/projection-bin/test_l_bracket_stress_3d \
    --evaluate-maximum-field "$field" OUT/$backend-gradient.csv >OUT/$backend-field.json
done
python3 benchmarks/check_bracket_principal_fixed_field.py "$field" OUT
python3 benchmarks/compare_bracket_solver_tolerance.py ORIGINAL TIGHT
```

### Line-search trace

Set `TOPD2_BRACKET_LINE_SEARCH_TRACE` to a CSV output path to record each
candidate and its acceptance decision. The 10-update tight-CG runs first
accept different step sizes at update 9. Serial accepts 0.0625 and CUDA
accepts 0.125. Earlier candidates already show small response differences.
The traced and untraced histories match exactly on each backend.

The [trace comparison](../docs/assets/data/bracket-line-search-20261224/comparison.json)
locates the first different accepted step. The source of the preceding
gradient and candidate differences remains unverified.

```sh
TOPD2_ELASTICITY_COLORING=1 TOPD2_BRACKET_LINE_SEARCH_TRACE=OUT/serial.csv \
  python3 tools/topd2.py run cases/l-bracket-3d-maximum-principal-tight-10.json \
  --executable SERIAL_BUILD/topd2 --backend serial --output-dir OUT/serial --no-realization
# Repeat with CUDA_BUILD, backend cuda, and a distinct trace path.
python3 benchmarks/compare_bracket_line_search.py OUT/serial.csv OUT/cuda.csv
```

### Fields immediately before divergence

The [eight-update cases](../cases/l-bracket-3d-maximum-principal-tight-8.json)
stop before the first different accepted step. Their maximum physical-density
difference is 1.27e−4. Independent Q1 reanalysis gives a 23.2% relative
stress-gradient norm difference and a 8.04e−5 relative compliance-gradient
difference. The KS sample weights have total variation 0.0378. The top
samples have large eigenvalue gaps, at least 140.8, so the observed change
does not require a repeated top eigenvalue.

This measures sensitivity between two nearby fields. It does not identify
the first source of backend rounding differences or establish that changing
the KS parameter would resolve the trajectory discrepancy.

The [comparison](../docs/assets/data/bracket-predivergence-20261224/comparison.json)
can be reproduced with

```sh
python3 benchmarks/compare_bracket_predivergence.py SERIAL.density.csv CUDA.density.csv
```

### KS smoothing screen

Two separate ten-update maximum-principal cases reduce the KS parameter
from 2 to 0.5 and 0.2. Each bound is reset to preserve the initial absolute
slack of 0.56303. These are different response functions and bounds, so
their feasibility cannot certify the original constraint.

| KS parameter | Maximum scaled compliance gap | Maximum density gap | Parity at 1e−6 |
| --- | ---: | ---: | --- |
| 2 | 0.00418 at update 9 | see original trace | Failed |
| 0.5 | 7.36e−7 | 2.21e−4 | Failed |
| 0.2 | 1.27e−8 | 1.43e−5 | Failed |

Both smoothed cases pass independent final reassembly and history feasibility.
The lower parameter reduced compliance divergence in this screen. Neither
case passes the full history and density parity gate. The
[archives](../docs/assets/data/bracket-ks-smoothing-20261224/) retain the
distinct case inputs and audit results.

```sh
python3 benchmarks/compare_bracket_smoothing.py OUT \
  cases/l-bracket-3d-maximum-principal-smooth-10.json
```
