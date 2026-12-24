# Full MBB-style adaptation: independent Q1 reference

**Classification: internal adaptation, not a literature reproduction.** This
reference freezes the current full-domain setup: a 3×1 rectangle, Q1
plane-stress elasticity, a downward point load at the top center, a two-axis
pin at the bottom-left, and a vertical roller at the bottom-right. SIMP uses
penalty 3 and minimum stiffness ratio 0.001. The design filter remains the
density-weighted two-field filter; the independent solver consumes the
archived physical cell density.

The standalone NumPy/SciPy implementation assembles the Q1 operator with 2×2
Gauss integration and solves it with SciPy sparse direct solve. It reports a
full-material solid reference, the uniform 50% initial design, and the
archived optimized physical field. The script decodes the small inline VTU
arrays without VTK and checks the free residual, force balance, reaction, and
agreement with the archived application objectives.

| Grid | DoFs | Full-material solid | Uniform 50% reference / application initial | Optimized-field reference | Application final, CPU / CUDA | Relative final difference | CPU/CUDA density fields |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 12×4, one-update smoke | 130 | 10.931324306218 | 86.842695580682 / 86.842695580685 | 67.747676516817 | 67.747677441158 / — | 1.36e−8 | Serial only |
| 60×20, change-tolerance stop | 2,562 | 13.946987343795 | 110.800296673842 / 110.800296673871 | 24.856603961832 | 24.856604082391 / 24.856604082390 | 4.85e−9 | Identical cell values |
| 120×40, change-tolerance stop | 9,922 | 15.139284666399 | 120.272370737095 / 120.272370736713 | 25.790552004535 | 25.790552048452 / 25.790552048450 | 1.70e−9 | Identical cell values |

For both refined grids, CPU and CUDA optimization runs stop at the 0.01
design-change tolerance and export bit-identical Float32 cell-density fields.
The 60×20 run stops after 107 updates; the 120×40 run stops after 363
updates at the 0.01 design-change
tolerance. The 12×4 case remains a one-update smoke. These optimization
results are fixed setup evidence, not proof that the full-domain adaptation
matches published MBB conventions or is mesh converged.

All reference solves use the same three support constraints and resultant
point force −1. Across these grids, optimized-field free residuals are below
5.2e−13, vertical force imbalance is below 1e−12, and horizontal reaction is
below 1e−8. Each CPU/CUDA pair produced identical archived Float32 cell
densities after mapping by cell center. Densities, application summaries,
resolved settings, and reference outputs are archived under `benchmarks/data/`:
[12×4 reference](data/mbb-full-12x4-independent-reference.json),
[60×20 CPU reference](data/mbb-full-60x20-reference-cpu.json), and
[120×40 CPU reference](data/mbb-full-120x40-reference-cpu.json).

## Reproduction

Install the packages listed in
[`reference-requirements.txt`](reference-requirements.txt), then run the
default 12×4 reference:

```sh
python3 benchmarks/mbb_full_q1_reference.py
```

The 60×20 and 120×40 inputs are
[`cases/mbb-full-center-load-refined-60x20.json`](../cases/mbb-full-center-load-refined-60x20.json)
and [`cases/mbb-full-center-load-refined-120x40.json`](../cases/mbb-full-center-load-refined-120x40.json).
Each CPU/CUDA density CSV, application summary, resolved settings, and
machine-readable reference output is archived under `benchmarks/data/`. Each
reference JSON records the density-file SHA-256. To reproduce a refined
reference, use the corresponding command below (replace `cpu` with `cuda` to
check the matching CUDA archive):

```sh
python3 benchmarks/mbb_full_q1_reference.py \
  benchmarks/data/mbb-full-60x20-optimized-density.csv \
  --case cases/mbb-full-center-load-refined-60x20.json \
  --application-summary benchmarks/data/mbb-full-60x20-cpu-application-summary.json \
  --resolved-case benchmarks/data/mbb-full-60x20-cpu-resolved-case.json \
  --output /tmp/mbb-full-60x20-reference.json

python3 benchmarks/mbb_full_q1_reference.py \
  benchmarks/data/mbb-full-120x40-optimized-density.csv \
  --case cases/mbb-full-center-load-refined-120x40.json \
  --application-summary benchmarks/data/mbb-full-120x40-cpu-application-summary.json \
  --resolved-case benchmarks/data/mbb-full-120x40-cpu-resolved-case.json \
  --output /tmp/mbb-full-120x40-reference.json
```

The 60×20 and 120×40 results and density files are kept in `benchmarks/data/`:
the CPU and CUDA exported fields are bit-identical per resolution.

## 240×80 refinement screen

The [240×80 case](../cases/mbb-full-center-load-refined-240x80.json)
keeps the 3×1 domain, centered point load, corner supports, radius 0.075,
volume 0.5 and 0.01 change tolerance. Both backends reached the 500-update
cap with final compliance 27.0626772 and maximum design change 0.02555.
The 120×40 run reached change tolerance at 363 updates with compliance
25.7905520. The 4.93% increase on the finer grid is a fixed-budget
comparison. The point-load convention also makes refinement sensitive
to the load singularity.

Independent Q1 compliance agrees within 8.85e−10 relative. The backend
histories differ by at most 4.12e−11 in compliance and the exported
densities by 7.46e−9. Restricting the fine field by 2×2 averaging gives
mean absolute density difference 0.01663 from the 120×40 field.

The 0.5 threshold realization preserves the supports and load, retains
9724 cells (50.65% area), and passes watertightness checks. Its full-material
compliance is 23.63130681. Independent masked Q1 assembly agrees within
8.23e−12 relative. The solid and density models have different stiffness
laws. Neither run establishes optimized mesh convergence.

The [archive](../docs/assets/data/mbb-full-refinement-20261224/) contains
both run outputs, resource traces, the solid and independent comparisons.
Each run used a 600-second timeout, one thread and a 4 GiB address-space cap.
Serial took 202.13 seconds and CUDA took 187.15 seconds. These are single
measurements. The CUDA backend accelerates design kernels while PDE solves
remain on the host.

```sh
casefile=cases/mbb-full-center-load-refined-240x80.json
python3 tools/topd2.py run "$casefile" --executable BUILD/topd2 --backend serial --output-dir OUT/serial --no-realization
python3 tools/topd2.py run "$casefile" --executable CUDA_BUILD/topd2 --backend cuda --output-dir OUT/cuda --no-realization
p=OUT/serial/mbb-full-center-load-refined-240x80
python3 benchmarks/mbb_full_q1_reference.py "$p.vtu" --case "$casefile" --application-summary "$p.optimization.json" --resolved-case "$p.resolved.json" --output OUT/reference.json
python3 benchmarks/check_mbb_full_solid.py "$p.resolved.json" OUT/solid.profile.json OUT/solid.reanalysis.json
```

The final command checks the profile and native reanalysis from the archive
or from the full-domain realization pipeline.

### Fixed-solid refinement

The same 240×80 threshold mask was subdivided without changing its geometry.
The point load and corner supports remain fixed. The native solid results are

| Element | Refinement level | DoFs | Compliance |
| --- | --- | ---: | ---: |
| Q1 | 0 | 20,928 | 23.63130681 |
| Q1 | 1 | 80,760 | 24.92956158 |
| Q1 | 2 | 317,112 | 26.16215059 |
| Q2 | 0 | 80,760 | 25.65327375 |
| Q2 | 1 | 317,112 | 26.86633095 |

All residuals are below 5e−12 and vertical force imbalance below 5e−10.
The independent Q1 level-1 result agrees within 3.47e−11 relative.
The Q2 level-1 run used 1,359,424 KiB peak RSS under the 4 GiB cap.
Higher assembled levels were not attempted. The increasing compliance
is consistent with sensitivity to the point-load and support singularities.
These values do not establish a finite continuum limit.

```sh
ulimit -v 4194304
BUILD/topd2 --solid-mbb-full-profile ARCHIVE/solid.profile.json --solid-output OUT/solid-q1-level1.json --young-modulus 1 --poisson-ratio .3 --point-force -1 --solid-fe-degree 1 --solid-refinement-level 1 --linear-solver SparseDirectUMFPACK --solver-tolerance 1e-10 --solver-max-iterations 3000
python3 benchmarks/check_mbb_full_solid.py ARCHIVE/serial/mbb-full-center-load-refined-240x80.resolved.json ARCHIVE/solid.profile.json OUT/solid-q1-level1.json --refinement-level 1
```
