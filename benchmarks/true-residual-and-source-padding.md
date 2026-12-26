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

The experimental log-barrier continuation uses individual stress and
displacement inequalities and checks candidate fields against zero-floor
stiffness. Its small-grid directional derivative check gives 1.42e−11.
The source-grid continuation and matched strict-CG workload are still running
at this checkpoint.

```sh
build/reference-venv/bin/python benchmarks/rutsch_source_barrier.py --check-gradient
```
