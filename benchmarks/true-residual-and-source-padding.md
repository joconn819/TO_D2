# True CG residuals and source-bracket padding

## Linear solves

CG now recomputes the true residual after its recursive convergence test.
If the requested tolerance is missed, it restarts from the current solution
with a tighter recursive tolerance. All restarts share the original linear
iteration limit. Strict solves still fail if that limit is reached.

Projected 2D single-load MMA/RAMP checkpoints now restore the projection
continuation parameter from the completed update count. The projected
restart regression interrupts during continuation and compares the resumed
history, solve trace, density and summary with the uninterrupted run.
The original unprojected realization regression remains separate. Serialized
Serial and CUDA builds and all 368 Serial and 606 CUDA tests pass.

The matched 512 × 256 workload completed 20 updates and 23 solves.
The maximum solve count was 32,193 and the maximum true residual was
4.9843208e−9 against the requested 5e−9. Final compliance was
3.0202030 at volume 0.4. The optimization stopped at the comparison's
20-update limit.

[CG solve trace](../docs/assets/data/true-residual-20261225/cg-linear-solves.csv)
· [Optimization summary](../docs/assets/data/true-residual-20261225/cg-optimization.json)

## Source-bracket hypothesis

The source figure shows 0.2 m dimensions near the loaded corner. We tested
the hypothesis that the stress constraint also excludes the 0.2 m square
adjacent to the load. The paper does not establish that interpretation
unambiguously. The edge-band exclusion remains in effect as well.

The exact-stiffness 200 × 200 field has volume 0.27084801, stress
utilization 0.99983502 and displacement utilization 0.99999999. Independent
Q1 reassembly agrees within 6.52e-12 relative, with state residual 2.06e-11.
The local descent stopped without a feasible improving step. Its directional
derivative audit failed the 2e-5 threshold at 2.34e-4, so stationarity
remains unqualified.

[Field](../docs/assets/data/true-residual-20261225/source-load-pad.json)
· [Independent state audit](../docs/assets/data/true-residual-20261225/source-load-pad-audit.json)
· [Refined KKT audit](../docs/assets/data/true-residual-20261225/source-load-pad-refined-kkt.json)

To reproduce the state audit, use the reference Python environment and run

```sh
build/reference-venv/bin/python benchmarks/check_rutsch_volume_pilot.py \
  docs/assets/data/true-residual-20261225/source-load-pad.json
build/reference-venv/bin/python benchmarks/check_rutsch_local_kkt.py \
  docs/assets/data/true-residual-20261225/source-load-pad.json --output /tmp/kkt.json
```

## Barrier experiment

The initial log-barrier continuation used individual stress and displacement
inequalities. Its first two completed stages reduced volume but violated
the displacement limit at zero-floor stiffness by 16.6% and 15.5%.
The run was interrupted. A revised continuation adds an increasing penalty
and safety margin, checks candidates against zero-floor stiffness, and saves
stage checkpoints. Its small-grid directional derivative check gives 1.42e−11.
The penalized continuation completed. Its final field needed a solid-fraction
restoration of 0.001 to satisfy both constraints. The restored volume is
0.25461321, stress utilization is 0.88076119 and displacement utilization
is 0.99985403. Independent extended-precision reassembly agrees to 3.33e−16
and has a relative state residual of 3.94e−15. The refined KKT audit passes
its derivative check at 8.23e−8 but gives projected stationarity 0.59157
and complementarity 0.32481. This is a feasible improvement, with stationarity
still open. A subsequent refined continuation improves the feasible volume to
0.25423379. Stress and displacement utilizations are 0.88133308 and
0.99995182. Independent reassembly agrees to 8.88e−16. The KKT audit gives
stationarity 0.52104 and complementarity 0.18545. Its last penalty stage
ended abnormally without a step. A guarded local descent improves feasible volume to 0.25390478 and
projected stationarity to 0.42277. Independent reassembly agrees to
4.08e−14. It stopped without a feasible accepted step. A subsequent
line search extends backtracking to objective precision and is running.

[Unpenalized diagnostic](../docs/assets/data/true-residual-20261225/unpenalized-barrier-diagnostic.json)

A stress-only descent control produced a snapshot whose displacement
utilization was 12,301.65 in the optimizer and 1.13 in independent
reassembly. The control was interrupted after this discrepancy. Its apparent
volume improvement is unqualified and the displacement constraint was
deliberately absent from this control.

[Stress-only diagnostic](../docs/assets/data/true-residual-20261225/stress-only-diagnostic.json)

```sh
build/reference-venv/bin/python benchmarks/rutsch_source_barrier.py --check-gradient
```

To run or resume the revised continuation, use the same seed file for both
commands. The checkpoint resumes at the next completed stage and repeats
any interrupted stage.

```sh
PY=build/reference-venv/bin/python
SEED=docs/assets/data/true-residual-20261225/source-load-pad.json
$PY benchmarks/rutsch_source_barrier.py "$SEED" --load-pad-exclusion --output /tmp/barrier.json
$PY benchmarks/rutsch_source_barrier.py "$SEED" --load-pad-exclusion --output /tmp/barrier.json --resume-from /tmp/barrier.json.progress.json
```

## Restored field and refined continuation

[Continuation checkpoint](../docs/assets/data/true-residual-20261225/penalized-barrier-progress.json)
· [Restored field](../docs/assets/data/true-residual-20261225/source-restored.json)
· [State audit](../docs/assets/data/true-residual-20261225/source-restored-audit.json)
· [KKT audit](../docs/assets/data/true-residual-20261225/source-restored-kkt.json)

```sh
PY=build/reference-venv/bin/python
D=docs/assets/data/true-residual-20261225
$PY benchmarks/rutsch_restore_barrier.py "$D/penalized-barrier-progress.json" --solid-fraction .001 --output /tmp/restored.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/restored.json
$PY benchmarks/check_rutsch_local_kkt.py /tmp/restored.json --output /tmp/kkt.json
$PY benchmarks/rutsch_source_barrier.py --check-gradient --refined
$PY benchmarks/rutsch_source_barrier.py "$D/source-restored.json" --load-pad-exclusion --refined --output /tmp/refined.json
```

[Refined field](../docs/assets/data/true-residual-20261225/source-refined.json)
· [State audit](../docs/assets/data/true-residual-20261225/source-refined-audit.json)
· [KKT audit](../docs/assets/data/true-residual-20261225/source-refined-kkt.json)

The local descent method can use refined state and adjoint residuals with
`--refined`. It checks all inequalities on trial designs and uses up to
64 selected derivatives in each refined subproblem. The small-grid
Jacobian and barrier gradient checks pass.

## Guarded local descent

An initial refined descent produced a field that failed independent
reassembly despite a small state residual. The guarded method independently
reassembles each prospective accepted field and rejects mismatches. Its
15 accepted updates pass the state audit. Stationarity and complementarity
remain 0.42277 and 0.13297.

[Guarded field](../docs/assets/data/true-residual-20261225/source-guarded.json)
· [State audit](../docs/assets/data/true-residual-20261225/source-guarded-audit.json)
· [KKT audit](../docs/assets/data/true-residual-20261225/source-guarded-kkt.json)

```sh
PY=build/reference-venv/bin/python
D=docs/assets/data/true-residual-20261225
$PY benchmarks/rutsch_source_local_descent.py "$D/source-refined.json" --padding active --correction --trust-region --load-pad-exclusion --refined --checkpoint-file /tmp/guarded-checkpoint.json --output /tmp/guarded.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/guarded.json
$PY benchmarks/check_rutsch_local_kkt.py /tmp/guarded.json --output /tmp/guarded-kkt.json
```

## Temporary design-bound continuation

The 0.001 lower bound restricts the search path. The output is evaluated
against the original stress and displacement inequalities and audited with
the original design bounds. This does not establish stationarity for the
original problem.

[Search seed](../docs/assets/data/true-residual-20261225/source-search-seed.json)
· [Field](../docs/assets/data/true-residual-20261225/source-bounded-search.json)
· [State audit](../docs/assets/data/true-residual-20261225/source-bounded-audit.json)
· [KKT audit](../docs/assets/data/true-residual-20261225/source-bounded-kkt.json)

```sh
PY=build/reference-venv/bin/python
D=docs/assets/data/true-residual-20261225
$PY benchmarks/rutsch_source_barrier.py "$D/source-search-seed.json" --load-pad-exclusion --refined --design-minimum .001 --output /tmp/bounded.json
$PY benchmarks/rutsch_source_barrier.py /tmp/bounded.json --load-pad-exclusion --refined --design-minimum .0001 --output /tmp/finer.json
```

[0.0001-bound field](../docs/assets/data/true-residual-20261225/source-bounded-finer.json)
· [State audit](../docs/assets/data/true-residual-20261225/source-finer-audit.json)
· [KKT audit](../docs/assets/data/true-residual-20261225/source-finer-kkt.json)

## Remaining source qualification

The original-bound continuation and the refined augmented-Lagrangian
attempt did not improve the retained field. The latter oscillated around
the displacement bound as penalties increased and stopped at numerical
stagnation. A maximum-residual multiplier fit independently reproduces
stationarity 0.04290 and complementarity 0.03320. The derivative check
passes at 9.45e−6. The state audit passes at 5.89e−15 relative.

The 0.2 m load-neighborhood stress exclusion remains a hypothesis.
The source does not specify that exclusion unambiguously. Source-matched
qualification requires the actual padding convention and a stationary
solution under that convention. The retained field is feasible for the
stated hypothesis only.

[Search diagnostics](../docs/assets/data/true-residual-20261225/source-search-diagnostics.json)
· [Maximum-norm KKT audit](../docs/assets/data/true-residual-20261225/source-finer-kkt-linf.json)

```sh
PY=build/reference-venv/bin/python
D=docs/assets/data/true-residual-20261225
$PY benchmarks/rutsch_source_barrier.py "$D/source-bounded-finer.json" --load-pad-exclusion --refined --output /tmp/original-bound.json
$PY benchmarks/check_rutsch_local_kkt.py "$D/source-bounded-finer.json" --fit-norm maximum --output /tmp/maximum-kkt.json
$PY benchmarks/rutsch_source_al_refined.py "$D/source-bounded-finer.json" --kkt "$D/source-finer-kkt.json" --output /tmp/al.json
```
