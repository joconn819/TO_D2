# L-bracket stress reference in 2D and 3D

The L-bracket is a useful stress test because its reentrant corner concentrates
stress. The independent NumPy/SciPy Q1 reference implements plane stress in
2D and full isotropic elasticity in 3D. The 3D geometry is the same true
notch extruded 0.2 units through the thickness. Both use a unit square outer
envelope, 0.4-wide legs, a fixed top edge/face and a unit downward resultant
distributed uniformly over the last 0.05 of the inner horizontal edge or
its extruded face. Young's modulus is 1 and Poisson's ratio is 0.25. The 2D
model uses unit thickness. There are no elements in the notch.

## Stress definition

Stress is computed from the interpolated cell modulus and the Q1 strain at
2×2 or 2×2×2 Gauss points. The modulus is `0.001 + 0.999 rho³`.
The sampling region excludes points with y ≥ 0.9 and points within 0.1 of
the reentrant corner (0.4, 0.4) or the load center (0.975, 0.4). The same
physical exclusions extend through the 3D thickness. They avoid reporting
a mesh-dependent sharp-corner or boundary peak as a converged stress.

The response is the volume-normalized log-mean-exp of sampled von Mises
stress, with parameter 2 in the stated unit system. Equal Gauss weights
apply on these uniform grids. This response can be below the sampled
maximum and does not guarantee a maximum-stress bound. The reference
computes the explicit stress derivative and solves the transposed
equilibrium system for the total density derivative. The compliance
derivative uses the symmetric fixed-load state.

## Verification and optimization

| Dimension | Grid | Stress directional error | Free residual |
|---|---|---:|---:|
| 2D | 20×20 | 1.25e−6 | 5.96e−13 |
| 2D | 40×40 | 1.15e−6 | 1.58e−12 |
| 3D | 20×20×2 envelope | 2.02e−7 | 8.82e−13 |
| 3D | 40×40×4 envelope | 3.28e−7 | 3.37e−12 |

The all-solid 20×20 plane-stress compliance, scaled to the existing
70 GPa and 200 kN case, is 62.2654672176. It matches the independent
deal.II/Gmsh result. The reference checks also verify vertical force balance,
von Mises identities, compliance gradients, and filter-transposed gradients.

A bounded SLSQP pilot minimizes compliance with volume ≤ 0.4 and the KS
response limited to its uniform-density initial value. A radial density
filter with physical radius 0.075 is applied over active cells. The 3D
successful run shares design variables through the thickness while solving
the full 3D state.

| Case | Updates | Initial → final compliance | Final volume | Normalized stress residual | Status |
|---|---:|---:|---:|---:|---|
| 2D 20×20 | 376 | 1678.03 → 480.69 | 0.400000 | 9.50e−9 | SLSQP success |
| 3D 20×20×2, shared design | 400 | 8335.10 → 2284.86 | 0.400000 | 6.23e−9 | SLSQP success |
| 3D 20×20×2, independent cells | 800 | 8335.10 → 2249.17 | 0.400000 | 1.38e−6 | Iteration limit |

The independent-cell 3D result remains unconverged. The successful runs are
coarse reference pilots. They do not establish mesh independence, a bound
on the excluded stresses, or native application support for 3D stress
constraints. The application currently supports the separate 2D generated
plane-strain KS constraint. Integrating true-notch plane-stress and 3D
constraints into its response catalog remains open.

## Thresholded-solid stress screen

The native Gmsh solid reanalysis now evaluates von Mises stress at the same 2×2 Q1 Gauss points on retained solid cells and reports the maximum as a sampled maximum with its sample count. A 20×20 normalized-stress case was optimized for 100 updates and realized at density threshold 0.3. The thresholded solid retains 143 of 256 active cells. Under the case load and material units, its compliance is 155.8605, maximum displacement 165.8105, and maximum sampled von Mises stress 68.5396 over 572 samples. The free residual is 3.11e−13 and vertical force imbalance is 5.80e−13. This value does not bound the continuous stress peak and the solid geometry is not equivalent to the ersatz-density optimization state. A threshold of 0.5 yielded a point-contact boundary rejected by the current profile tracer. A corrected global DoF sampling path replaces the earlier invalid local-vector lookup. The result and inputs are archived under `docs/assets/data/l-bracket-realized-stress-20261216/`.

## Reproduce

Install the NumPy/SciPy dependencies in `benchmarks/reference-requirements.txt`.
Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` and keep processes under
4 GiB. Run the following from the repository root.

```bash
python3 tests/test_l_bracket_stress_reference.py
python3 benchmarks/l_bracket_stress_reference.py --n 40 --nz 4
python3 benchmarks/l_bracket_stress_optimization.py --n 20 --iterations 800 --output /tmp/l-2d.json --density-output /tmp/l-2d.csv
python3 benchmarks/l_bracket_stress_optimization.py --n 20 --nz 2 --extruded-design --iterations 800 --output /tmp/l-3d.json --density-output /tmp/l-3d.csv
```

[Recorded metrics, histories and cell densities](../docs/assets/data/l-bracket-stress/)
include the independent-cell 3D attempt. Omit `--extruded-design` to
reproduce that attempt.

## Native 2D case

The Gmsh L-bracket cases explicitly select
`volume_normalized_log_mean_exp`. The evaluator subtracts
`log(sample_count)/ks_parameter` from the conservative log-sum-exp; its
sample derivatives are unchanged. This matches the independent reference's
equal-weight, volume-normalized response on these uniform quadrature grids
and supports one physical limit across meshes. The response is not a
conservative upper bound on the sampled maximum. The filtered adjoint passes a
directional finite-difference check at 3.99e−6 relative. The initial 20×20
response agrees with the independent reference within 2e−10 absolute.

Both feasible cases use the same stress limit, 32.71891178, set to 1.2 times
the 20×20 uniform-design reference response. At 100 updates, the 20×20 case
reaches compliance 413.0654, volume 0.399891 and response 32.718036. Its
maximum history normalized stress residual is 8.91e−7. At the same update cap,
the 40×40 case reaches compliance 419.0887, volume 0.399952 and response
32.718198; its maximum history residual is 4.71e−7. Both maintain the volume
bound and pass the state-solve checks. The fixed-budget runs do not establish
design convergence. The normalized response does not bound the sampled peak
or the excluded corner/load singularities.

Restricting the 40×40 final density by averaging each group of four cells
onto its corresponding 20×20 cell gives a mean absolute density difference
of 0.0480 and 96.1% agreement at threshold 0.5. The threshold-solid counts are
112 on the coarse design and 106 on the restricted fine design. The fine-grid
compliance is 1.46% higher. This is a single fixed-budget pair, not a mesh
convergence certificate; the transferred comparison is included in the
archive summary.

[Native history and density](../docs/assets/data/l-bracket-native-stress/)
are archived with the case output. The focused tests are
`gmsh_l_bracket_stress` and `gmsh_l_bracket_stress_case`. The native 3D pilot is described below.

The optional `feasible_line_search` setting on the Gmsh stress constraint
checks the actual filtered volume and stress before accepting each MMA
step. It requires a feasible initial design, halves rejected steps up to
20 times, and resets MMA after a shortened step. A failed search stops
with `feasible_step_not_found`. The stress tolerance is 1e−6 times the
declared scale.

The histories, densities, and resolved inputs for both meshes are in the
[normalized stress archive](../docs/assets/data/l-bracket-native-stress-normalized-20261216/summary.json).
The earlier unnormalized histories remain in their dated archive and are
superseded for these cases. Reproduce the 20×20 run with

```bash
python3 tools/topd2.py run cases/l-bracket-20x20-ks-stress-feasible.json \
  --executable build/repo-serial/verified-bin/topd2 --output-dir /tmp/l-bracket-feasible
```

The [40×40 case](../cases/l-bracket-40x40-ks-stress-feasible.json) uses the
same normalized response, physical geometry, filter radius, parameter and
bound.

## Native 3D pilot

The fixed-geometry pilot is available through the case runner:

```bash
python3 tools/topd2.py validate cases/l-bracket-3d-ks-stress-pilot.json
python3 tools/topd2.py run cases/l-bracket-3d-ks-stress-pilot.json \
  --executable build/repo-serial/verified-bin/topd2 --output-dir /tmp/l-bracket-3d
```

The case accepts 20×20 or 40×40 envelope grids with one to four depth
cells, subject to the cell cap. Geometry, unit downward resultant, unit
modulus, Poisson ratio 0.25, Q1, SIMP and Serial execution are fixed.
The aggregation, stress bound, scale, KS parameter, filter radius, volume,
move limit and update budget are selectable. The runner writes a history, a summary
and an optional density CSV with cell centers. Checkpoints, realization,
other materials and general 3D response selection remain unsupported.
The `l_bracket_stress_3d_case` test compares the case outputs against
the native pilot command and checks density-output suppression.

### Uniform-density mesh screen

The [fixed-density measurements](../docs/assets/data/l-bracket-native-stress-3d/uniform-mesh-screen.json)
cover 20×20×2, 20×20×4, 40×40×2 and 40×40×4 at density 0.4.
Compliance ranges from 8335.10 to 8485.26. The maximum relative
system residual is 1.12e−12 and peak RSS is at most 269,568 KiB.
The unnormalized KS increases from 149.30 to 154.87 as the sample count
increases from 3,616 to 28,928. Its value depends on the number of
samples. The corresponding log-mean-exp values are 145.20 and 149.73.
This is the legacy conservative-aggregation screen. The normalized
optimization cases below now use a common physical bound across 20 and 40
meshes; the fixed-density screen remains useful for showing the sample-count
offset in the conservative KS value.

```bash
python3 benchmarks/l_bracket_stress_mesh.py \
  --executable build/repo-serial/verified-bin/topd2 --output /tmp/l-bracket-mesh.json
```

The screen uses zero optimization updates and a 4 GiB process limit.

The application also exposes a bounded CPU Serial pilot for the extruded
true-notch geometry. Its unit modulus, unit resultant, thickness, sampling
region and density law match the independent reference. The low-level native
evaluator retains conservative KS aggregation; the case runner now offers
volume-normalized log-mean-exp and uses it for both 20×20×2 and 40×40×4 case
files. The native evaluator checks both grids against the independent assembly.
Stress directional errors are 3.05e−7 and 1.44e−7, respectively. The
40×40×4 check uses 279,372 KiB peak RSS under the 4 GiB cap.

The 20×20×2 constrained MMA pilot uses a 0.02 move limit and checks the
actual stress and volume before accepting a trial. It halves an infeasible
step up to 20 times and resets MMA history after a shortened step. It
requires a feasible uniform start. An earlier 0.05 unguarded trial failed
at update 26, so that setting is unqualified.

Both meshes use the same normalized stress bound, 174.23948949, based on 1.2
times the 20×20×2 uniform-density reference response. At 100 updates the
20×20×2 case reaches compliance 3467.2261, volume 0.399500, and stress
174.225241. Its maximum history normalized stress residual is 4.58e−7 and the
free-system residual is 1.96e−13. The 40×40×4 case reaches compliance
3345.6740, volume 0.399431, and stress 174.235781. Its maximum history
normalized stress residual is 8.32e−7 and the free-system residual is
5.49e−13. Both use 100 updates and pass all recorded stress and volume gates.
Restricting the fine design by averaging each group of eight cells gives a
mean absolute density difference of 0.01368 and 95.3% threshold agreement;
the fine compliance is 3.51% lower. This two-mesh comparison is not a
convergence certificate. The [case archive](../docs/assets/data/l-bracket-native-stress-3d-normalized-20261216/summary.json)
contains both histories, density fields and resolved cases. Realized-solid
stress checks and a finer 3D mesh remain open.

The checked-in [`40×40×4 case`](../cases/l-bracket-40x40x4-ks-stress-pilot.json)
reproduces the finer optimization rung with the shared normalized bound.

```bash
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
build/repo-serial/topd2 --l-bracket-stress-3d-pilot /tmp/lbr3d/pilot \
  --nx 20 --nz 2 --iterations 100 --move-limit 0.02 \
  --stress-upper-bound 174.23948949152148 --stress-scale 145.1995745762679 \
  --stress-aggregation volume_normalized_log_mean_exp
```

[Native 3D history, density and resource record](../docs/assets/data/l-bracket-native-stress-3d/)
are accompanied by focused tests `l_bracket_stress_3d`,
`l_bracket_stress_3d_refined`, `l_bracket_stress_3d_optimization` and
`l_bracket_stress_3d_pilot`.
