# Regional elasticity with robust projection

The generated 8×4 plane-strain cantilever contains fixed solid and keep-out
cells. The filter sees their fixed input values. Physical fields restore
those values after projection. The eroded field drives compliance, the
intermediate field is reported, and the dilated field measures design-only
volume. Passive cells contribute zero physical sensitivity and zero volume
weight. The transpose filter can still couple their input values to active
outputs.

The regional volume correction shifts only active variables within their
move limits. Each trial expands the fixed input, filters and projects it,
then integrates the design-cell volume. The OC/MMA volume constraint uses
the derivative of this same map. GCMMA, regularization, checkpoints and
multiple loads remain outside the regional projection contract.

The [independent check](elasticity_regional_projection.py) assembles Q1
elasticity, checks objective and volume derivatives by central differences,
and predicts the first OC update and nonlinear volume correction. Serial
and CUDA agree with the predicted reported density within 2.49e−8. The
largest objective and volume derivative errors are 7.65e−9 and 3.86e−9.
See the [results](../docs/assets/data/elasticity-regional-projection-20261221.json).

Run with `build/reference-venv/bin/python benchmarks/elasticity_regional_projection.py --serial build/repo-serial/projection-bin/topd2 --cuda build/repo-cuda/projection-bin/topd2`.
The check covers a fixed projection parameter and one OC update.
