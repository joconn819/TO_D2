# Matched filtered SAND Schur preconditioner comparison

This fixed-budget comparison replays the same two-load 32×16 elasticity SAND case, warm-start field, physical filter radius (0.1875), and 20-update cap with two Schur solve variants. Both use Serial, one OpenMP/BLAS thread, and a 4 GiB virtual-memory limit. The runs are probes, not converged designs.

| Metric | Existing unscaled Schur | Diagonal equilibration + guarded refinement |
| --- | ---: | ---: |
| Accepted updates | 19 | 19 |
| QP solves | 64 | 64 |
| Matrix-free GMRES iterations | 128 | 128 |
| Average GMRES iterations/QP | 2.0 | 2.0 |
| Maximum true KKT residual | 2.03e−10 | 2.30e−10 |
| Recovered linear failures | 0 | 0 |
| QP solve time | 58.46 s | 71.99 s |
| Peak RSS | 253,448 KiB | 295,768 KiB |

The proposed equilibration/refinement did not reduce iterations or residuals and increased QP time and memory in this matched probe. The code change was discarded; the existing preconditioner remains active. This early segment also cannot explain the 11.3-iteration average across the separate 2,399-update filtered run, where the late trajectory is much harder. A useful next investigation is per-solve Schur conditioning, sparse-factor fill, and GMRES behavior on representative late states, before choosing another preconditioner.

Both runs share the same initial field and finish at compliance approximately 9.373076, volume approximately 0.398024, and projected stationarity approximately 4.26635. The configured iteration cap is reached, so neither result is a stationary design. Independent NAND response gaps are below 6e−14 and PDE residuals below 7e−15.

## Files

- `case.json`, `initial-design.*`, `initial-design-staged.json`: shared case and warm-start input
- `unscaled/`: existing solver outputs and configuration
- `equilibrated/`: trial outputs and configuration
- `resource-unscaled.txt`, `resource-equilibrated.txt`: measured process summaries

To replay either variant, use a fresh `--output-dir` and the case file. The unscaled variant corresponds to the committed baseline implementation; the equilibrated variant records the now-discarded experiment.

## Follow-up on the filtered GMRES failure

The separate 32×16 uniform-start solve with filter radius 0.1875 stopped when
GMRES reached 10,000 iterations at relative residual 1.02e−4. It produced no
optimization checkpoint. Its matrix-free configuration already uses restart
150, a 1e−7 tolerance, and a Schur solve built from the limited-memory inverse
Hessian. The equilibration probe above therefore does not support changing the
Schur scaling. A new regression compares the low-rank inverse representation
used by the Schur builder with the two-loop inverse after dynamic scale updates;
it passes. The failure remains unexplained, and the next useful evidence is
late-state Schur pivot and true-residual data across GMRES restarts.
