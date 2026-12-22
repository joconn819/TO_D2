# Independent supports and limits for elasticity A/B

The [bounded Q1 pilot](../cases/elasticity-ab-supports-2d.json) minimizes
case A compliance with a shared volume limit. A clamps the left edge and
loads the right edge downward. B clamps the bottom edge and applies lateral
traction on the top. A has a regional von Mises limit and B has a point
displacement-magnitude limit. Each state has its own free degrees of freedom.
The constraints remain separate when the case order changes.

The plane-strain model uses SIMP and a physical distance-weighted density
filter. The stress response is an unnormalized KS upper bound on
cell-center samples in the specified region. It does not bound stress
between samples. The displacement uses bilinear interpolation at the point.
Analytical adjoints include the direct stress dependence on density and the
filter transpose.

## Results and limits

The 8×4 SLSQP pilot terminates after 63 iterations. A compliance falls from
127.212 to 59.067 at volume 0.4. The A KS value is 2.05000000001 against
2.05 Pa and the B displacement is 65.000000003 against 65 m. These are
normalized material and load inputs in the fixture's consistent units.
Directional checks have a maximum relative gap of 6.39e−8. An independent
3D Q1 element restricted to plane strain agrees on the final responses
within 3.70e−14 relative. The native single-load A compliance control agrees
within 5.72e−14. Isolated, reordered and changed-B-support checks
pass. The [archive](../docs/assets/data/elasticity-ab-supports-20261220/)
contains the design and verification output.

The case runner now exposes this dense CPU reference pilot, capped at
128 cells. It writes the resolved case, iteration history and final design
and response report. The pilot accepts only its documented boundary and
response choices. The [native MMA comparison](native-ab.md) now checks separate clamps
and regional samples on both backends. Its coarse cell-center limits
pass, while a denser stress replay and mesh refinement expose violations.
Broader response types and scale qualification remain open.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build/reference-venv/bin/python tools/topd2.py validate \
  cases/elasticity-ab-supports-2d.json --explain
build/reference-venv/bin/python tools/topd2.py run \
  cases/elasticity-ab-supports-2d.json --output-dir /tmp/ab
build/reference-venv/bin/python tests/check_elasticity_ab_supports.py \
  --solution /tmp/ab/elasticity-ab-supports-2d.optimization.json \
  --executable "$PWD/build/repo-serial/projection-bin/topd2"
```
