# 3D bracket independent SLSQP diagnostic

The independent Q1 model starts from the [native warm-start design](../cases/l-bracket-3d-max-principal-stress-start.csv)
for the 20×20×2 bracket. Two SLSQP calls each reached the 300-iteration
limit. The second ended at compliance 2040.1892 and conservative KS
148.000330, slightly above the bound of 148.

A projected stress-gradient correction with a volume projection produced
a feasible design. The largest raw-density change was 9.51e−6. Its
compliance is 2040.1946, volume fraction 0.39999990, conservative KS
147.999990 and sampled maximum 147.08550. The projected stationarity
infinity norm is 1.69e−4 under the [documented scaling](bracket-extended-stress.md).
The repair is a feasibility adjustment. Neither SLSQP call reported
successful termination.

Zero-update native evaluations on both builds reproduce the repaired
physical density within 1.84e−15 and KS within 1.50e−10 absolute.
The native checks use the original bound of 148. These checks verify
the response at one design and do not establish native optimizer parity.

```sh
export OPENBLAS_NUM_THREADS=1
python3 benchmarks/solve_bracket_3d_slsqp.py \
  cases/l-bracket-3d-max-principal-stress-start.csv OUT1
python3 benchmarks/solve_bracket_3d_slsqp.py OUT1/design.csv OUT2
python3 benchmarks/repair_bracket_3d_feasibility.py OUT2/design.csv OUT3
```

Each SLSQP command exits nonzero on its iteration limit after writing the
design and history. The recorded runs used a 300 s and 240 s wall cap
respectively, one thread and a 4 GiB process memory cap. The
[archive](../docs/assets/data/bracket-slsqp-3d-20261224/) includes both
histories, the repaired design and the native response audit.
Run `python3 benchmarks/check_bracket_3d_slsqp.py ARCHIVE` to check the
saved native responses against independent reanalysis.

## Minimum-principal case

The same two-call protocol with `--mode minimum` starts from
`cases/l-bracket-3d-min-principal-stress-start.csv`. Both calls reached
300 iterations. The second call returned conservative KS −125.50182,
outside the −125.5 lower bound. Projected-gradient repair changed raw
density by at most 1.07e−4. The repaired design has compliance
1900.4563, volume 0.39999918, KS −125.49999 and sampled minimum
−123.98576. Its projected stationarity infinity norm is 8.35e−4.
Both native builds reproduce KS within 2.46e−10 absolute.

```sh
python3 benchmarks/solve_bracket_3d_slsqp.py \
  cases/l-bracket-3d-min-principal-stress-start.csv OUT1 --mode minimum
python3 benchmarks/solve_bracket_3d_slsqp.py OUT1/design.csv OUT2 --mode minimum
python3 benchmarks/repair_bracket_3d_feasibility.py OUT2/design.csv OUT3 --mode minimum
python3 benchmarks/check_bracket_3d_slsqp.py ARCHIVE --mode minimum
```

The [minimum-principal archive](../docs/assets/data/bracket-slsqp-min-3d-20261224/)
records both iteration-limited histories and the repaired fixed-design
checks. The solver clips filtered densities at 1 to remove summation
roundoff at the upper bound.

## Native optimization from repaired references

Ten native MMA updates from each repaired design pass independent
final reassembly and the existing 1e−6 normalized constraint tolerance.
The maximum-principal density gap is 4.00e−12 and the minimum-principal
gap is 7.98e−13 across builds. Final KS values are 148.0001433 and
−125.5001212 respectively. Both slightly exceed their exact allowable
in the unfavorable direction while remaining within the numerical
tolerance. The runs reach their ten-update limit and do not certify
stationarity.

```sh
OPENBLAS_NUM_THREADS=1 python3 benchmarks/audit_bracket_slsqp_native.py \
  docs/assets/data/bracket-native-slsqp-start-20261224
```

The [native archive](../docs/assets/data/bracket-native-slsqp-start-20261224/)
contains the four runs and independent audit. Each case uses its
corresponding repaired CSV as the initial raw design.

The native raw designs also permit independent KKT diagnostics. The
maximum-principal projected stationarity infinity norm is 1.72e−4
and the minimum-principal norm is 3.79e−4 under the documented scaling.
These are fitted-multiplier diagnostics. Neither native run uses a
stationarity stopping rule.

## Optional native KKT stopping

The 3D case option `optimization.stationarity_tolerance` enables the
existing original-inequality KKT estimator. Its value must lie in (0,1).
The default is disabled. The estimator fits nonnegative multipliers on
free variables and projects bound-active gradient violations. It
normalizes stationarity and complementarity by the maximum absolute
objective-gradient component. Its scale differs from the independent
Python diagnostic above.

The stop requires primal and dual feasibility, bound feasibility,
normalized complementarity and normalized stationarity within the
requested tolerance. The existing line search retains its separate
stress and volume tolerances. An initial design can satisfy a loose
tolerance before any update.

At tolerance 0.01, both 20-update principal cases reached the iteration
limit. The normalized stationarity was 0.2292 for maximum principal
and 0.1511 for minimum principal. Both builds agree in density within
2.88e−12. The independent reassembly checks pass. A deliberately loose
0.99 test exercises the initial stopping path. It supplies no scientific
convergence evidence.

```sh
OPENBLAS_NUM_THREADS=1 python3 benchmarks/audit_bracket_kkt_stop.py \
  docs/assets/data/bracket-kkt-stop-20261224
```

The [KKT archive](../docs/assets/data/bracket-kkt-stop-20261224/)
contains native results, independent reassembly and focused test logs.

## Volume-corrected KKT trials

The 3D KKT-enabled line search scales trial raw densities toward 0.001
when their linear filtered volume exceeds the target. A 1e−13 margin
keeps the trial within the volume bound. The default path remains unchanged.

The repeated 20-update reference starts reach the iteration cap.
Normalized stationarity is 0.22923 for maximum principal and 0.15106
for minimum principal. Density gaps are 2.88e−12 and 1.61e−12.
Independent reassembly passes the existing normalized stress tolerance.
The correction does not establish stationarity convergence.

The [corrected archive](../docs/assets/data/bracket-3d-kkt-volume-correction-20261224/)
contains the histories and audit. Both builds pass the focused volume
correction test.

## Unit-step projected stationarity

The optional 3D `optimization.stationarity_metric: "unit_step_projection"`
uses the dimensionless objective gradient already scaled by the initial
compliance (or initial absolute stress for a stress objective). It fits
nonnegative inequality multipliers to the squared unit-step box-projected
gradient and complementarity residuals. Coordinate minimization searches
the piecewise quadratic breakpoints for each multiplier, with at most
12 sweeps. The existing stopping metric remains the default.

The new stop requires the configured tolerance for both projected
stationarity and complementarity, volume within 1e−9 of its bound, and
normalized stress violation at most 1e−6. The output reports
`projected_kkt_converged` separately from the legacy `kkt_converged`
field. The unit step and objective scaling are part of the definition.

At tolerance 0.01 the two reference-start cases stop at update zero on
both builds. This evaluates the supplied designs. The maximum-principal
unit-step residual is 0.000691 and the minimum-principal residual is
0.00366. A stricter minimum-principal case at 0.001 reaches the
20-update cap with residual 0.001387. It remains unconverged under that
criterion. The independent SciPy projected-gradient fit agrees with
the native residuals on the 20-update designs within 1.1e−11.
These tests do not establish convergence from a uniform start.

[Native runs and independent audits](../docs/assets/data/bracket-projected-kkt-20261224/)
include the strict capped results and a comparison of the breakpoint
sweep with the earlier direct interval evaluation. Reproduce the stop
cases with `tools/topd2.py run` and the corresponding files in `cases/`.
Run the independent audit with

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/audit_bracket_3d_projected_kkt.py RUN_DIRECTORY --stopped --output AUDIT.json
```

## Uniform-origin study with feasibility restoration

Direct uniform starts at the tight bounds 148 and −125.5 are rejected
by the native feasibility preflight. Independent uniform-field evaluation
gives conservative KS 151.5335 and −129.1915 respectively. Relaxing the
bounds to 152 and −130 permits 20 native Serial updates from uniform
density. Both stop at the update cap.

For minimum principal stress the projected-gradient repair restores the
tight bound from that native result. For maximum principal stress the
same one-direction repair cannot bracket a feasible root. A separate
300-iteration SLSQP call followed by repair produces a feasible start.
SLSQP reaches its iteration limit. These paths include external
optimization or repair and do not establish a fully native uniform-start
trajectory.

The subsequent tight-bound native runs use 20 updates and tolerance 0.001.

| Measure | Serial compliance | Unit-step stationarity | Complementarity | Stop |
|---|---:|---:|---:|---|
| Maximum principal | 2054.6929 | 0.001206 | 1.20e−5 | Update cap |
| Minimum principal | 5754.0017 | 0.054937 | 0.003604 | Update cap |

CUDA agrees in the independent stationarity audit within 4e−9.
The maximum-principal normalized stress violation is 9.17e−7, within
the existing 1e−6 primal tolerance. The minimum-principal stress is
feasible. Neither satisfies the requested stationarity tolerance.

The [archive](../docs/assets/data/bracket-uniform-kkt-20261224/)
contains relaxed runs, extracted raw designs, repairs, native tight runs
and independent audits. The maximum SLSQP iteration-limit record and
direct uniform-start rejections are included.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TOPD2_ELASTICITY_COLORING=1
d=docs/assets/data/bracket-uniform-kkt-20261224
python3 benchmarks/extract_bracket_raw_design.py \
  "$d/minimum-relaxed/bracket-3d-minimum-uniform-relaxed.density.csv" /tmp/minimum.csv
python3 benchmarks/repair_bracket_3d_feasibility.py /tmp/minimum.csv /tmp/minimum-repair --mode minimum
python3 benchmarks/solve_bracket_3d_slsqp.py "$d/maximum-candidate.csv" /tmp/maximum-slsqp --iterations 300
python3 benchmarks/repair_bracket_3d_feasibility.py /tmp/maximum-slsqp/design.csv /tmp/maximum-repair --mode maximum
python3 benchmarks/audit_bracket_uniform_kkt.py RUN_DIRECTORY --output /tmp/audit.json
```

The SLSQP command returns nonzero on its recorded iteration cap after
writing the design. Tight cases use the archived repaired designs.
