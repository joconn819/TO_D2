# Smooth cantilever optimizer comparison

A standalone SciPy reference compares SLSQP and trust-constr on 8×4 and
16×8 generated plane-strain cantilevers. Both use the same two-field
density filter, SIMP compliance, bounds and one physical-volume inequality.
The objective is scaled by initial compliance. This pilot uses Serial
NumPy/SciPy. The case runner exposes both methods through a bounded
reference adapter. It has no native CUDA implementation.

Trust-constr uses an exact reduced Hessian. Its directional product is
checked against central differences of the design gradient. The largest
relative difference is 9.1e−8. Projected stationarity is measured using
a fitted nonnegative volume multiplier and bound projection.

| Grid | Method | Iterations | Compliance | Projected stationarity |
|---|---|---:|---:|---:|
| 8×4 | SLSQP | 42 | 9.48777 | 7.2e−7 |
| 8×4 | trust-constr | 58 | 9.44605 | 3.8e−7 |
| 16×8 | SLSQP | 197 | 9.42012 | 1.8e−8 |
| 16×8 | trust-constr | 62 | 9.40962 | 1.2e−5 |

All final volume fractions are 0.4 within 1e−8. Both methods pass the
projected stationarity gate of 3e−5 and the complementarity gate of 3e−5.
The objectives differ by up to 0.45%, consistent with distinct local
solutions of the nonconvex SIMP problem.

An earlier BFGS run missed the projected stationarity gate on 16×8.
A low initial barrier also failed the gate. The final runs use the
directionally checked exact Hessian and feasible bounds. The iteration
cap remains 300 and the wall-time cap is 180 seconds per run.

Run `build/reference-venv/bin/python benchmarks/trust_region_cantilever.py
--nx 16 --method trust-constr` on one line with BLAS threads set to one.
[Measured results](../docs/assets/data/trust-region-cantilever-20261221/)
are archived.

## Case runner

Use the reference Python environment to validate or run
`cases/elasticity-slsqp-pilot.json` and
`cases/elasticity-trust-constr-pilot.json`. The adapter supports 8×4 and
16×8 meshes with fixed geometry, load, material, filter and volume settings.
It writes design and physical density CSVs, an iteration history and a
qualification summary. The 16×8 case-runner outputs pass an independent
Q1 reanalysis. See the [pilot outputs](../docs/assets/data/trust-region-pilot-20261221/).

```bash
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python tools/topd2.py run   cases/elasticity-trust-constr-pilot.json --output-dir /tmp/trust-pilot
```

The pilot rejects native executable, CUDA, checkpoint and realization
options. It does not extend the native optimizer registry.
