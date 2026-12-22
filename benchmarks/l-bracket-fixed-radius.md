# Fixed-radius refinement of the true-notch L-bracket

The peak in every sharp solid lies beside the re-entrant corner. The 80²
and 160² Serial solids differ by just 0.005% in compliance, yet the peak
increases by 37%. A cell peak at a sharp notch does not give a converged
allowable stress. The interior column excludes the top 0.1 m and disks
of radius 0.1 m about (0.4, 0.4) and (0.975, 0.4). It still includes
new corners created by thresholding.

![Stress fields on three grids](../docs/assets/data/bracket-fixed-radius-20261222/solid.svg)

| Grid | Updates Serial / CUDA | Density compliance, Serial | Solid cells | Solid fraction | Solid compliance, Serial | All samples, MPa | Interior, MPa |
|---|---:|---:|---:|---:|---:|---:|---:|
| 40² | 77 / 77 | 131.64722 | 431 / 1,024 | 42.09% | 108.57682 | 17.09 | 9.01 |
| 80² | 159 / 159 | 131.87514 | 1,680 / 4,096 | 41.02% | 106.98841 | 23.16 | 9.46 |
| 160² | 448 / 474 | 132.61661 | 6,665 / 16,384 | 40.68% | 106.98304 | 31.74 | 9.21 |

The 1 m square has a 0.6 m square cutout, a clamped top and −200 kN
on the inner load edge. Q1 plane stress uses unit thickness, E = 70 GPa,
ν = 0.25 and four Gauss samples per retained cell. The display STL is
extruded 0.05 m. That thickness does not enter the 2D solve. These runs
minimize compliance with MMA, a 0.036 m density filter and a 40% active
area budget. Stress is a diagnostic. The separate KS cases use unit
loads, a different filter, a different stiffness floor and a stress bound.

## Physical volume and stopping

The filtered volume is the dot product of cell areas with filtered
densities. The row-normalized filter H requires the design derivative
Hᵀ times cell areas. The earlier code exported this derivative but passed
raw areas to MMA. The first extended runs reached 0.4000990 and 0.4003888
on the two coarser grids. All updates now use the filtered derivative,
including constrained and stress-objective paths. Across all six corrected
histories the absolute volume error is below 5.5 × 10⁻¹⁴ and the true state
residual below 6.5 × 10⁻¹². All six threshold-0.5 solids with attachment
cells **exceed the 40% budget**. Their lower compliance benefits from
additional material and the elimination of intermediate densities.

The runner and application now pass the requested change tolerance.
The four-update control stops after one update at 0.3 and runs all four
at zero. Each table entry stops at the first maximum design change ≤0.01
within 500 updates. This criterion alone does not establish stationarity.
The earlier 100-update archive had a minimum change above 0.023 and
used the old constraint gradient. Use its saved mask for replay.

Restricting fine densities by cell overlap gives Serial mean absolute
differences of 0.05268 and 0.02037, with 94.92% and 98.34% agreement
at 0.5 before attachments. The CUDA design kernels use host direct
state solves in this study. Relative final compliance differences stay
below 2.76 × 10⁻⁷. Maximum density differences reach 0.00344 on the
finest grid, where two mask entries differ despite equal retained counts.
The 160² runs used 86.85 s and 91.42 s, with peak RSS 202,712 and
405,032 KiB. No timing comparison is intended.

## Matrix-free sharp replay

On both builds direct, portable CG and portable CG-Jacobi agree within
1.7 × 10⁻¹¹ relative in compliance, displacement maximum, vertical reaction
and sampled maximum across the full, optimized and two heterogeneous
plane-stress and plane-strain checks. The old 429-cell and corrected
431-cell masks are separate controls. The new 40² portable optimization
also stops after 77 updates and reproduces the direct mask. Its sharp
CG-Jacobi solve takes 569 iterations on both builds. The portable operator
assigns zero stiffness to removed cells, constrains unused nodes and
forms no global stiffness matrix. Host quadrature recovers reactions and
stress. Direct and SSOR solvers require assembled storage.

[Independent audit](../docs/assets/data/bracket-fixed-radius-20261222/audit.json)
uses SciPy Q1 assembly in geometric order. The largest relative difference
in density compliance, sharp compliance and sharp peak is 2.89 × 10⁻¹⁰.
The [archive](../docs/assets/data/bracket-fixed-radius-20261222/) contains
fields, masks, histories, resource traces and both operator comparisons.

## Reproduce

Use one thread, a 4 GiB virtual memory limit and one build at a time.
Run from the repository root with the toolkit runtime available for CUDA.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
for b in serial cuda; do
  exe=build/repo-$b/projection-bin/topd2
  for n in 40 80 160; do
    name=l-bracket-${n}x${n}-fixed-radius
    out=/tmp/bracket-review/$b/$n
    timeout 3600s python3 tools/topd2.py run cases/$name.json --backend "$b" \
      --executable "$exe" --output-dir "$out"
    for suffix in optimization.json history.csv cell-centers.csv density.csv \
        solid-mask.csv realization.json solid-reanalysis.json; do
      cp "$out/$name.$suffix" "$out/$suffix"
    done
  done
  python3 tools/topd2.py run cases/l-bracket-40x40-portable-realization.json \
    --backend "$b" --executable "$exe" --output-dir /tmp/bracket-review/$b/portable
  python3 tests/check_bracket_solid_operators.py --executable "$exe" \
    --optimized-mask /tmp/bracket-review/$b/40/solid-mask.csv
done
build/reference-venv/bin/python benchmarks/l_bracket_fixed_radius.py \
  /tmp/bracket-review --figure /tmp/solid.svg
```
