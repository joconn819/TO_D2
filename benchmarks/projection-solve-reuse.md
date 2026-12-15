# Projected state solve reuse

The 2D and 3D heat and elasticity loops and full MBB optimization retain the
previously evaluated state when the projection parameter is unchanged. A
parameter change still triggers a fresh evaluation before the design update.
Material continuation and the updated design retain their existing evaluations.

Four-update fixtures compare the preserved baseline executable with the
updated executable. With fixed projection, state solves fall from nine to five.
With two continuation steps, they fall from nine to seven. Compliance, volume,
and maximum design-change histories match exactly in all six fixtures.
The [elasticity results](../docs/assets/data/projection-solve-reuse-20261215.json)
and [heat results](../docs/assets/data/heat-projection-solve-reuse-20261215.json)
include executable hashes. These small fixtures do not establish large-run
wall-time savings.

Run the regression with

```sh
ctest --test-dir build/repo-serial -R '^projection_solve_reuse_serial$' --output-on-failure --parallel 1
```
