# Elasticity regularization gradients and schedule

The 2D elasticity optimizer now adds the regularization derivative in design
coordinates after mapping the compliance derivative. Previously the design
gradient was treated as a physical gradient and filtered a second time.
For robust projection, the compliance derivative uses the eroded field and
the regularization derivative uses the intermediate field.

The [independent check](elasticity_regularization_gradient.py) differentiates
the discrete gradient, double-well and phase-field penalties, checks the
combined objective by central differences, and predicts two OC updates.
It uses weights 0.01 and 0.02 before reaching 0.03. Both backends pass with
and without robust projection. Maximum density error is 2.98e−8, including
VTU float precision. Maximum directional error is 4.03e−9.

The [qualified screen](../docs/assets/data/regularization-qualified-20261221/)
repeats the 20-update matched sweep after this correction. A separate
[solid screen](regularization_solid_screen.py) compares fixed low, fixed high
and linear phase-field weights on 24×12 and 12×6×6 elasticity grids.
The threshold is 0.5 and attachment cells are included in extraction.
Both backends produce the same solid compliances to roundoff.

| Dimension | Weight treatment | Gray fraction | Last design change | Solid compliance |
| --- | --- | ---: | ---: | ---: |
| 2D | Low | 0.7431 | 0.03737 | 5.50983 |
| 2D | High | 0.7431 | 0.03735 | 5.50983 |
| 2D | Linear | 0.7431 | 0.03732 | 5.50983 |
| 3D | Low | 0.3333 | 0.02742 | 0.115574 |
| 3D | High | 0.3889 | 0.08263 | 0.112686 |
| 3D | Linear | 0.3796 | 0.08025 | 0.112686 |

All design volumes are 0.4. Solid free residuals are below 7.64e−14.
The 20-update runs remain in motion. The screen does not establish a
converged optimum or a preferred schedule. Earlier sweep archives predate
the 2D gradient correction.

Run the derivative check with
`build/reference-venv/bin/python benchmarks/elasticity_regularization_gradient.py --serial build/repo-serial/projection-bin/topd2 --cuda build/repo-cuda/projection-bin/topd2`.
The sweep and solid-screen scripts accept the executable and backend as
arguments. Set the CUDA toolkit library path for CUDA runs.
