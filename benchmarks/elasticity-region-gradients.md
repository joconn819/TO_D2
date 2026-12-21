# Regional elasticity interface derivatives

The generated 8×4 cantilever tests both uniform material roles and named
materials with distinct Young’s moduli. Each has 26 design cells, four fixed
solid cells and two keep-out cells. Fixed values enter the filter input and
are restored in the physical field. Only design cells count toward volume.

The [independent checker](elasticity_region_gradients.py) assembles Q1
plane-strain stiffness, differentiates compliance, masks passive physical
sensitivities, applies the filter transpose and gathers active variables.
It checks objective and volume directional derivatives by central differences.
It also predicts the native first OC update using the affine fixed-volume
offset. Serial and CUDA agree with the predicted physical density within
2.9e−8, including VTU float precision. Objective and volume derivative
errors are recorded in [the checks](../docs/assets/data/elasticity-region-gradients-20261221/checks.json).

Run with `build/reference-venv/bin/python benchmarks/elasticity_region_gradients.py
--serial build/repo-serial/projection-bin/topd2 --cuda build/repo-cuda/projection-bin/topd2`
on one line. This verifies the two-field density mapping for the stated cases.
Projection, regularization and other regional combinations require separate checks.
