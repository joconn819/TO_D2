# L-bracket optimized stress peaks

**Historical 2D optimization fields.** See the [corrected filtered-volume
comparison](l-bracket-filtered-stress.md) for current 2D stress designs.
The 3D results and the checks on saved fields retain their original scope.

The [independent audit](../docs/assets/data/l-bracket-optimized-peaks-20261216/audit.json)
reassembles each saved density field and samples von Mises stress at Q1
Gauss points in the specified stress region. It checks the native final
compliance and KS response, and checks feasibility and residuals across
the saved histories.

| Case | KS value | Sampled peak | Bound | Peak / bound |
| --- | ---: | ---: | ---: | ---: |
| 2D 20² normalized | 32.7180 | 34.6552 | 32.7189 | 1.0592 |
| 2D 40² normalized | 32.7182 | 35.1323 | 32.7189 | 1.0738 |
| 3D 20²×2 normalized | 174.2252 | 177.3786 | 174.2395 | 1.0180 |
| 3D 40²×4 normalized | 174.2358 | 177.8414 | 174.2395 | 1.0207 |
| 2D 20² conservative | 32.7046 | 31.3959 | 32.7189 | 0.9596 |
| 3D 20²×2 conservative | 174.1586 | 173.0912 | 174.2395 | 0.9934 |

Normalized log-mean-exp can fall below the sampled maximum. The
conservative log-sum-exp bounds it from above; its value changes with
the number of samples. The two new conservative cases use the same
physical bounds as their normalized counterparts and complete 100
updates at the iteration limit. They demonstrate sampled feasibility
for these meshes, not optimizer convergence or a bound on continuous
stress. The sampling region excludes the specified support and load
neighborhoods.

## Sharp-solid screen

The [2D](../docs/assets/data/l-bracket-optimized-peaks-20261216/conservative-realized-2d.json)
and [3D](../docs/assets/data/l-bracket-optimized-peaks-20261216/conservative-realized-3d.json)
threshold sweeps reanalyze the conservative designs with full solid material.
At threshold 0.2 the sampled peaks are 52.96 and 236.47 respectively,
above the density-model bounds. At 0.4 the peaks rise to 647.68 and
2926.95; at 0.5 and 0.6 geometry checks reject point contact or
disconnected anchors. Solid sampling covers all retained cells, including
the neighborhoods excluded from the optimization response. The density
constraint cannot certify a realized part.

## Reproduction

The [case archives](../docs/assets/data/l-bracket-optimized-peaks-20261216/)
include histories, densities, resolved inputs and resource traces.
The executable SHA-256 was
`7edc6224d2b0da2c0efa8da9c0863b79699750bd6486d0f6bda8b44cce88bd98`.
Runs used one thread, a 4 GiB address-space cap and a 600 s timeout.
Use `benchmarks/l_bracket_optimized_peak_audit.py` with repeated
`--case DIRECTORY N NZ` arguments; use NZ=0 for 2D. The audit requires
NumPy and SciPy.

## Conservative refinement

The [2D 40² run and independent audit](../docs/assets/data/l-bracket-conservative-refinement-20261216/2d-40/)
complete 100 updates with conservative KS 32.71528 and sampled peak
31.03124 against bound 32.71891 (peak/bound 0.94842). The independent
audit is [here](../docs/assets/data/l-bracket-conservative-refinement-20261216/2d-40-audit.json).
This is a fixed-budget result. Uniform starts at 80² and 160² exceed
the same conservative bound initially (32.7621 and 33.4859); the strict
feasible line search rejects those starts. A coarse field can be transferred
with `tools/transfer_l_bracket_design.py` for a warm start. It is filtered
again on the target grid, so feasibility must be checked again.

The [3D 40²×4 audit](../docs/assets/data/l-bracket-conservative-refinement-20261216/3d-40-audit.json)
passes the same sampled bound after 40 updates: peak 172.91763 against
174.23949, ratio 0.99241. The 20²×2 comparison used 100 updates, so the
[restricted density comparison](../docs/assets/data/l-bracket-conservative-refinement-20261216/3d-comparison.json)
is a fixed-budget screen: mean absolute difference 0.02788 and threshold
agreement 95.70%. The separate 100-update fine run hit its 600 s cap after
46 updates; its [partial history](../docs/assets/data/l-bracket-conservative-refinement-20261216/3d-100-timeout/)
contains no final density.

### Feasible starts and 80² result

The transferred 40² physical field is filtered again at 80² and starts at
KS 39.0345 and volume 0.400051; strict line search rejects it. A uniform
80² start has KS 32.7621, above the fixed 32.7189 bound. A relaxed 32.77
seed completed 100 steps, but restarting directly at the target failed the
MMA move feasibility check. The [restoration traces](../docs/assets/data/l-bracket-conservative-refinement-20261216/)
use projected stress descent with the linear filtered volume constraint. One
step from uniform gives KS 31.3655 at volume 0.4 (80²) and KS 32.1376
at volume 0.4 (160²). The raw design can be exported and restarted without
filtering the physical field twice.

The [80² restored run](../docs/assets/data/l-bracket-conservative-refinement-20261216/2d-80/)
completes 100 updates with peak 31.07743, bound 32.71891 and conservative
KS 32.71880. The independent audit passes all saved history gates. Restricting
80² density to 40² gives mean absolute difference 0.01755 and 96.875%
threshold agreement. Both runs stop at their budgets.

Recreate a seed with `python3 tools/restore_l_bracket_stress.py --case
cases/l-bracket-80x80-conservative-stress.json --executable PATH_TO_TOPD2
--output SEED.json --trace TRACE.json` (one shell command). Run the matching
`conservative-restored` case with `--raw-design-output RAW.json` to preserve
the optimizer variables for a later restart.

![Physical density fields and sampled peak ratios](../docs/assets/figures/l-bracket-refinement.svg)

The figure uses physical density; 3D panels average through thickness.
Regenerate with `python3 benchmarks/plot_l_bracket_refinement.py OUTPUT.svg`
using Matplotlib and NumPy.

The [160² run](../docs/assets/data/l-bracket-conservative-refinement-20261216/2d-160/)
also completes 100 updates. Its sampled peak is 30.64553 (0.93663 of the
bound), conservative KS is 32.71843, and the [independent audit](../docs/assets/data/l-bracket-conservative-refinement-20261216/2d-160-audit.json)
passes. The [80² to 160² comparison](../docs/assets/data/l-bracket-conservative-refinement-20261216/2d-80-160-comparison.json)
has mean absolute restricted density difference 0.01271 and 98.706%
threshold agreement. The designs are fixed budget and use different feasible
restorations; this is a refinement screen, not proof of mesh convergence.

### Native design backend comparison

The 80² restored CUDA design also passes the independent peak audit
(31.07743). Across 101 states the maximum Serial/CUDA relative gaps are
2.72e−7 for compliance and 2.81e−7 for KS; maximum physical density
difference is 1.05e−6. See [backend parity](../docs/assets/data/l-bracket-conservative-refinement-20261216/2d-80-backend-parity.json)
and [CUDA audit](../docs/assets/data/l-bracket-conservative-refinement-20261216/2d-80-cuda-audit.json).
The native Gmsh finite element solves remain on the CPU; CUDA executes the
design kernels. Both focused Gmsh stress CTests pass.

### Matched 3D update budget

A new [20²×2 run](../docs/assets/data/l-bracket-conservative-refinement-20261216/3d-20-equal40/)
uses the same 40-update budget as the 40²×4 run. Its independent
[sampled audit](../docs/assets/data/l-bracket-conservative-refinement-20261216/3d-20-equal40-audit.json)
finds peak 173.32086 against 174.23949. The [matched restriction](../docs/assets/data/l-bracket-conservative-refinement-20261216/3d-equal40-comparison.json)
gives mean absolute density difference 0.01032 and 95.703% threshold
agreement. Both runs stop at the update limit; this is a matched budget
screen, not a convergence result. The 20²×2 case uses
`cases/l-bracket-20x20x2-conservative-stress-40updates.json` and the same
native executable and resource limits as the preceding refinement.
