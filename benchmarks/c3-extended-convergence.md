# Extended large-grid convergence

The sequential scheduler uses the preserved `build/repo-serial/topd2` executable (SHA-256 `8fa3693b7c6be8b029cab2093b4af8bde2a180e9a56940f8dfd6ea378234981f`), one thread, a 4 GiB process cap, and a 3,600 s limit per run. The archive contains resolved inputs, execution records, histories, solver traces and scale manifests. The 3D elasticity default repeat is byte identical to the fresh history.

| Case | Updates | Stop | Final maximum change | Final objective |
|---|---:|---|---:|---:|
| 2D elasticity default | 750 | iteration limit | 0.0520514 | 2.86536 |
| 2D elasticity stress | 350 | iteration limit | 0.1 | 3.22557 |
| 3D elasticity default | 267 | change tolerance | 0.00977403 | 0.143743 |
| 2D heat default | 1600 | iteration limit | 0.0288051 | 1.68473 |
| 2D heat stress | 550 | iteration limit | 0.1 | 1.93220 |

All completed runs pass the residual and volume qualification gates. Change tolerance is 0.01; an iteration limit is not convergence. The heat stress history is byte identical to the earlier screen using a different executable hash. Both stress VTUs pass XML validation; the compressed archive hashes match the original files. The [archive](../docs/assets/data/c3-convergence-extended-20261216/summary.json) records individual measurements.

Reproduce with `python3 tools/c3_run_convergence.py cases/c3-convergence-extended /tmp/c3-extended --executable build/repo-serial/topd2 --repeat-converged`. The scheduler skips recorded executions and repeats only cases that reached change tolerance.
