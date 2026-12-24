# Extended principal-stress probes

The conservative 2D cases were extended to 100 updates with a 300 s
per-run cap. Both builds completed. Independent Q1 reanalysis verifies
the sampled bounds and responses. The minimum-principal pair passes
trajectory parity with a maximum density gap of 2.76e−11. The
maximum-principal pair fails with a gap of 0.01145. Its first history
failures occur at updates 64 for KS, 67 for compliance and 75 for
maximum design change. The reason for the divergence remains open.

The 3D warm-started 100-update Serial probes exceeded the same time cap.
The maximum-principal run recorded update 80 and the minimum-principal
run recorded update 90. Both partial histories satisfy the reported
KS and volume bounds. Neither produced a final density field. The CUDA
pairs were skipped after the Serial eligibility failures. No convergence
or independent final-state result is claimed for these probes.

The [2D archive](../docs/assets/data/bracket-conservative-2d-100-20261224/)
and [3D partial archive](../docs/assets/data/bracket-warm-100-20261224/)
retain the evidence.

```sh
export OPENBLAS_NUM_THREADS=1 TOPD2_ELASTICITY_COLORING=1
python3 benchmarks/audit_bracket_principal_2d_40.py OUT2 --conservative --updates 100
python3 benchmarks/audit_bracket_timeout.py cases/l-bracket-3d-maximum-principal-warm-100.json \
  docs/assets/data/bracket-warm-100-20261224/maximum-serial/*.progress.csv
```

The 3D limit remains 300 s per probe. A longer run or new hardware needs
an explicit budget decision. The partial histories cannot establish
final sampled-stress feasibility.

## 2D maximum-principal line search

Optional `TOPD2_GMSH_BRACKET_LINE_SEARCH_TRACE=PATH` records each candidate.
The traced histories match the original 100-update runs exactly on each
backend. The first different accepted step occurs at update 75. Serial
accepts 0.125 with stress 31.10083, while CUDA accepts 0.5 with stress
31.10005. The Serial 0.25 candidate has stress 31.10353, just above the
allowed 31.10344 including tolerance. Candidate responses had already
diverged before this step. The trace locates a decision and does not
establish the source of the earlier differences.

```sh
python3 benchmarks/compare_bracket_line_search_2d.py \
  docs/assets/data/bracket-line-search-2d-20261224
```

The [trace archive](../docs/assets/data/bracket-line-search-2d-20261224/)
contains both candidate histories and replay checks.

## 2D tighter state tolerance

Repeating the maximum-principal case with CG tolerance 1e−12 reduced
the final density gap from 0.01145 to 0.00479. Both runs satisfy the
sampled bound and independent Q1 reanalysis. The trajectory still fails
the existing parity gate. Tightening the state solve alone does not
resolve the discrepancy.

```sh
OPENBLAS_NUM_THREADS=1 python3 benchmarks/audit_bracket_principal_2d_40.py \
  docs/assets/data/bracket-tight-2d-100-20261224 --conservative --updates 100 --mode maximum --tag tight
```

The [tight-tolerance archive](../docs/assets/data/bracket-tight-2d-100-20261224/)
contains the two histories and independent audit.

## 2D fixed-design gradient check

The raw Serial design after 74 updates of the tight-tolerance case was
replayed with zero updates on both builds. An independent Q1 solve and
filter transpose give stress-gradient relative errors of 2.01e−11 or
less and compliance-gradient errors of 1.47e−12 or less. The two native
stress gradients differ by 1.10e−12 relative. This checks one shared
design. It does not establish agreement at every candidate or explain
the trajectory divergence.

```sh
export OPENBLAS_NUM_THREADS=1 TOPD2_ELASTICITY_COLORING=1
python3 benchmarks/check_bracket_2d_fixed_design.py \
  docs/assets/data/bracket-fixed-2d-74-20261224/design.json OUT \
  --serial SERIAL/topd2 --cuda CUDA/topd2
```

The [fixed-design archive](../docs/assets/data/bracket-fixed-2d-74-20261224/)
contains the restartable raw design, all cell gradients and the audit.
The source case is the tight maximum-principal case with its iteration
limit set to 74 and `--raw-design-output` enabled.

## Assembled direct solve and change stopping

A 100-update assembled UMFPACK pair still fails trajectory parity, with
a maximum density gap of 0.00701. Both fields pass the independent
sampled-stress and compliance checks.

A second direct pair allows 300 updates and stops at maximum design
change 0.001. Both builds stop at update 45 with a density gap of
3.42e−11. Independent reassembly verifies the sampled constraint and
compliance. Final compliance is 581.30 and volume fraction is 0.39884.
The feasibility line search can reduce the accepted change, so this
stopping condition does not certify stationarity. Continuing the
fixed-budget runs produced lower compliance, near 422, with differing
trajectories.

```sh
OPENBLAS_NUM_THREADS=1 python3 benchmarks/audit_bracket_principal_2d_40.py \
  docs/assets/data/bracket-change-2d-20261224 --conservative --updates 300 \
  --mode maximum --tag change --allow-early --require-parity
```

The [direct 100-update archive](../docs/assets/data/bracket-direct-2d-100-20261224/)
and [change-stop archive](../docs/assets/data/bracket-change-2d-20261224/)
retain the results. Both cases use the same conservative bound and filter.

## Independent projected KKT diagnostic

The saved raw designs allow independent gradients through the density
filter. The diagnostic scales compliance by its uniform-design value,
uses volume / 0.4 − 1 and (conservative KS − bound) / 25 as inequalities,
and fits nonnegative multipliers to the projected Lagrangian residual
and complementarity. The projection step is 1 on the raw bounds
[0.001, 1]. This is a scale-dependent diagnostic.

At the change stop, the projected infinity norm is 0.01048 and the
complementarity infinity norm is 0.00276 on both builds. At 100 fixed
updates the corresponding ranges are 0.00331–0.00358 and
0.000230–0.000244. The smaller residuals accompany lower compliance.
Neither run has a certified KKT stop. The fitted multipliers minimize a
combined residual and are not optimizer-reported multipliers.

```sh
OPENBLAS_NUM_THREADS=1 python3 benchmarks/audit_bracket_2d_stationarity.py \
  docs/assets/data/bracket-change-2d-20261224
OPENBLAS_NUM_THREADS=1 python3 benchmarks/audit_bracket_2d_stationarity.py \
  docs/assets/data/bracket-direct-2d-100-20261224
```

## Independent SLSQP continuation

Starting from the Serial 100-update raw design, an independent Q1 SLSQP
solve terminated successfully after 299 iterations. Compliance was
404.86548, volume fraction 0.4, conservative KS 31.1034146822 and sampled
maximum 30.27399. The projected stationarity infinity norm under the
same scaling was 3.55e−6 and complementarity was 1.04e−11. The solver
used a 300-iteration cap and objective tolerance 1e−10. This is one local
solution from a warm start. Both native builds match its fixed-design
stress gradient within 9.2e−12 relative.

```sh
export OPENBLAS_NUM_THREADS=1
python3 benchmarks/solve_bracket_2d_slsqp.py \
  docs/assets/data/bracket-direct-2d-100-20261224/serial-raw.json OUT
```

The [SLSQP archive](../docs/assets/data/bracket-slsqp-2d-20261224/)
includes the final design, history, KKT diagnostic and native fixed-design
checks. The SLSQP result provides a local reference for the native MMA
runs. It does not establish a global optimum.

## Native stationarity stopping

The Gmsh 2D bracket accepts an optional `optimization.stationarity_tolerance`.
It estimates nonnegative inequality multipliers on the raw design, including
the filter transpose and active bounds. The initial design and each accepted
update are checked. Zero disables this stopping criterion.

At tolerance 1e−4, all four direct-solve runs reach the 100-update cap.
The maximum-principal native normalized stationarity is 0.1401 on Serial
and 0.1531 on CUDA. The minimum-principal result is 0.008573 on both.
The maximum-principal density gap is 0.007005 and the minimum gap is
approximately 4.2e−12. Independent Q1 reanalysis passes the sampled bounds
at the recorded tolerance. The separate projected diagnostic uses a different
scaling and must not be read as the native stopping metric. A loose 0.99
tolerance verifies initial stopping on both builds.

The [run archive](../docs/assets/data/bracket-kkt-2d-20261224/) contains
histories, configurations, independent audits and focused test logs.

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/audit_bracket_2d_kkt_stop.py docs/assets/data/bracket-kkt-2d-20261224
```

## Reference-start KKT stop and volume correction

The original reference-start line search reached its volume acceptance
margin and stopped after ten updates. Its trace and diagnostic are in
the [reference-start archive](../docs/assets/data/bracket-2d-slsqp-kkt-20261224/).
For KKT-enabled feasible line searches, trial raw densities now scale
toward the minimum-density field when their affine filtered volume
exceeds the target. A 1e−13 relative margin keeps the trial inside the
volume bound. The correction uses the fixed contribution and the
precomputed volume gradient, including passive regions.

The corrected maximum-principal reference start stops on native KKT
tolerance 1e−4 after nine updates on both builds. Compliance is
404.865474, normalized stationarity 6.60e−5, and normalized
complementarity 1.85e−10 or less. The density gap is 7.83e−13. Independent
Q1 reanalysis passes the sampled bound at its stated tolerance.
The independent projected stationarity is 1.61e−6 under its separate
scaling. This demonstrates a local reference-start stop.

Four repeated uniform-start runs retain their 100-update limits and
stationarity values. See the [correction archive](../docs/assets/data/bracket-2d-kkt-volume-correction-20261224/).
The [reference-start case](../cases/l-bracket-2d-maximum-principal-slsqp-kkt-20.json)
uses the archived SLSQP design and a 20-update cap.

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/audit_bracket_2d_slsqp_kkt.py docs/assets/data/bracket-2d-slsqp-kkt-20261224
```
