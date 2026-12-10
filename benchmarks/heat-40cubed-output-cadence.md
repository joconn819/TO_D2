# 40³ heat output-cadence comparison

## Purpose

Close the Stage 2 output-mode gap for matrix-free 3D heat by repeating the archived 40×40×40 CPU Serial run with normal final-density output. Compare it with the optimization-only run under identical resolved settings. Both runs use NAND, Q1, OC, SIMP (p=3), a two-field density filter with physical radius 0.15, CG-Jacobi, target volume 0.4, and 20 outer updates.

## Evidence

| Measure | Optimization only | Normal output |
| --- | ---: | ---: |
| Run ID | `heat3d40-mfree-serial-02` | `heat-40cubed-matrixfree-normal-output-20261210` |
| Final thermal compliance | 2.91009892 | 2.91009892 |
| Final volume fraction | 0.4 | 0.4 |
| Updates | 20 / 20 | 20 / 20 |
| Wall time | 59.43 s | 154.05 s |
| Peak host RSS | 1,421,516,800 B | 1,209,655,296 B |
| Final density output | omitted | 64,000-cell VTU |
| Realization / solid reanalysis | skipped | skipped |

The two histories each contain 21 rows (initial evaluation plus 20 updates). Across every row, the maximum absolute differences are (1.05\times10^{-13}) for objective, (5.00\times10^{-15}) for volume fraction, (8.98\times10^{-14}) for maximum design change, and zero for gray fraction and material-law metadata. Solver iteration counts match in all 21 rows; maximum true-residual difference is (4.61\times10^{-15}). This is numerical agreement at floating-point roundoff scale, not a bitwise identity claim.

The normal-output case passed `tests/check_case_outputs.py`. Its manifest reports `status: completed`, `requested_output_cadence: normal`, and `large_cpu`; the VTU contains 64,000 cells and 512,000 points. No STL, realization record, or solid reanalysis was requested or produced. The run used 1.21 GB peak host RSS and 154 seconds wall time, within the Stage 2 48 GiB / 60-minute budget.

## Reproduction and artifacts

The checked-in input is [`cases/heat-volume-to-sink-3d-40cubed.json`](../cases/heat-volume-to-sink-3d-40cubed.json). The normal-output artifacts are archived under [`docs/assets/data/heat-volume-to-sink-3d-40cubed/matrix-free-normal-output/`](../docs/assets/data/heat-volume-to-sink-3d-40cubed/matrix-free-normal-output/), including the density VTU, optimization and linear-solve histories, resolved case, timing summary, and scale manifest. The optimization-only baseline is under [`docs/assets/data/heat-volume-to-sink-3d-40cubed/matrix-free/`](../docs/assets/data/heat-volume-to-sink-3d-40cubed/matrix-free/).

The earlier manifest schema did not admit the runner's `protocol.restart_checkpoint` field. The schema now describes that optional protocol record; the new run manifest validates against the updated Draft 2020-12 schema.
