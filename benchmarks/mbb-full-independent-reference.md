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
