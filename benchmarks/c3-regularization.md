# Stage 2.C.3 regularization coverage

The [raw probe archive](../docs/assets/data/c3-regularization-20261214/README.md)
records 12 large-grid four-update MMA runs with regularization disabled,
gradient-only, and double-well. Each covers 2D and 3D heat and elasticity.
The cases retain the existing robust projection, fixed SIMP, on-the-fly
filter and solver settings from the matched phase-field screen.

All runs maintained volume 0.4 and reached the update cap. Two 2D elasticity
first attempts exceeded the 1e−8 true-residual gate by 3.1% and 2.2%.
Repeating those cases with a 5e−9 solver tolerance reduced the maximum true
residuals to 5.43e−9 and 5.29e−9 respectively. Both attempts and retries
are archived. The maximum peak RSS was 401 MiB. These runs qualify the
tested switches at a fixed budget and do not establish convergence.

Use the commands in the archive README with the serialized Release executable.
