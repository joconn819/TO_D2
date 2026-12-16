# Matched NAND and SAND mesh screen

The [archived screen](../docs/assets/data/method-mesh-screen-20261216/summary.json)
compares 2D heat volume to sink and plane strain cantilever elasticity at 8×4
and 16×8. Within each pair, geometry, load patch, material, identity density
mapping, initial density and volume bound match. NAND uses OC; SAND uses SQP.
The five iteration setting produces five OC updates and four accepted SQP
updates in these implementations. Both stop at the budget.

| Physics | Mesh | Initial | NAND final | SAND final | SAND max KKT dimension |
|---|---|---:|---:|---:|---:|
| Heat | 8×4 | 55.1660 | 24.7508 | 53.3331 | 123 |
| Heat | 16×8 | 57.0595 | 25.2021 | 55.9176 | 435 |
| Elasticity | 8×4 | 20.7699 | 11.1449 | 14.9166 | 213 |
| Elasticity | 16×8 | 21.5824 | 10.4600 | 17.6503 | 741 |

All final volumes satisfy 0.4 to 1e−6. SAND PDE residuals are below 4.4e−15;
the elasticity independent NAND compliance gaps are below 6.8e−14.
The heat independent state gaps are below 2.1e−13. The SAND stationarity
estimates are large at this short budget. These values compare trajectories,
not converged optimizer quality or equal computational effort. The archived
folders include inputs, resolved cases, histories, optimizer traces and
resource measurements.

Run from a clean checkout with a serial build:

```sh
ulimit -v 4194304
python3 tools/run_method_mesh_screen.py --source . --executable BUILD/topd2 --output OUT
```

Each run has a 600 s limit, one thread and a 4 GiB address space cap. The
optional `--convergence` mode runs the 16×8 pairs to their configured stopping
rules or iteration caps.

## Longer 16×8 runs

The [convergence archive](../docs/assets/data/method-mesh-convergence-20261216/summary.json)
uses the same matched setup with the configured longer budgets.

| Physics | Method | Final | Stop |
|---|---|---:|---|
| Heat | NAND | 9.12538 | 500-update limit |
| Heat | SAND | 16.96968 | line search failed |
| Elasticity | NAND | 3.18441 | change tolerance, 137 updates |
| Elasticity | SAND | 3.60682 | line search failed |

Both SAND PDE residuals are below 5e−15, but stationarity estimates are
2956.5 and 2.385 respectively. Feasibility and a small PDE residual do not
establish optimizer convergence. The heat NAND run also reaches its cap.
The elasticity NAND change stop alone does not certify KKT stationarity.
No converged method ranking is established. No failed run was restarted.
