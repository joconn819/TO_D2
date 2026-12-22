# Corrected 2D L-bracket stress studies

The conservative KS constraint kept the largest sampled von Mises stress
below 32.71891 on every grid. With normalized log-mean-exp, the sampled
peak exceeded the same limit on every grid. On 160² the two formulations
give peaks of 30.59 and 35.94. They yield different designs, and the
conservative run has 32.7% higher compliance. These are 100-update results.

| Grid | Conservative KS | Peak | Compliance | Normalized KS | Peak | Compliance |
|---|---:|---:|---:|---:|---:|---:|
| 20² | 32.71697 | 31.61814 | 501.261 | 32.71892 | 34.62626 | 411.023 |
| 40² | 32.71864 | 31.06812 | 499.055 | 32.71875 | 35.07184 | 413.523 |
| 80² | 32.71685 | 31.03578 | 525.766 | 32.71871 | 35.51219 | 413.806 |
| 160² | 32.71871 | 30.58510 | 549.697 | 32.71865 | 35.93527 | 414.105 |

The table gives Serial results in the unit-load benchmark. At parameter 2,
normalizing the sum of exponentials subtracts log(sample count)/2 from the
conservative response on a given field. Only the conservative response
upper-bounds the samples. The 20² normalized result is slightly above
the nominal bound within the stated feasibility tolerance. Both measures
exclude points at y ≥ 0.9 and within 0.1 of (0.4, 0.4) or (0.975, 0.4).
Neither bounds unsampled points, the notch itself, or a thresholded solid.
See the [separate physical-load sharp study](l-bracket-fixed-radius.md).

All 16 histories meet the 40% design-volume budget within 1e−9,
the 1e−6 normalized stress-residual gate and the 1e−8 state-residual
gate. Independent SciPy reassembly matches final KS within 1.32e−10
relative and compliance within 1e−10 relative. Maximum absolute
Serial/CUDA density differences are below 3.76e−6. The direct displacement
and adjoint solves run on the host, with backend-specific design kernels.

The true-notch mesh, 0.075 filter, SIMP exponent 3 and stiffness floor
0.001 are held fixed. The corrected Hᵀ area derivative now enters MMA.
The 80² and 160² conservative runs use their checked-in restored initial
designs because the uniform starts violate the bound. Feasible line search
is enabled. All runs stop at the iteration limit. Restricting 160² to 80²
by overlap gives mean absolute differences of 0.01137 (conservative)
and 0.00610 (normalized). Similar density fields alone do not establish
stationarity or mesh convergence.

[Full audit](../docs/assets/data/bracket-ks-corrected-20261222/audit.json)
and [inputs, centers, densities, histories and resources](../docs/assets/data/bracket-ks-corrected-20261222/)
supersede the earlier 2D optimization histories. The 3D optimizer already
applied the filter transpose to the volume derivative. Its
[matched-budget checks](l-bracket-optimized-peaks.md#matched-3d-update-budget)
remain separate and keep the existing 60²×6 time stop.

## Reproduce

Run rows one at a time. Use the source cases in the repository for their
relative mesh and initial-design paths. For example, to run the finest
conservative case and independently check the archived result, use

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
timeout 3600s python3 tools/topd2.py run cases/l-bracket-160x160-conservative-restored.json \
  --backend serial --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/ks160
build/reference-venv/bin/python benchmarks/l_bracket_optimized_peak_audit.py \
  --case docs/assets/data/bracket-ks-corrected-20261222/serial/conservative-stress/160 160 0
```

Use the same grid's `ks-stress-feasible` case for the normalized comparison.
Use `conservative-stress` on 20² and 40², and `conservative-restored`
on 80² and 160². Change both the executable tree and backend for CUDA.
