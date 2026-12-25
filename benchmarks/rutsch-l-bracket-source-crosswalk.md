# L-shaped benchmark source crosswalk

Rutsch, Fina and Freitag, [Structural topology optimization with simultaneous
stress and displacement constraints considering multiple load cases](https://doi.org/10.1007/s00158-024-03954-0),
Section 4.1, Figure 3 and Tables 1–3 define the reference considered here.
The [author-hosted paper](https://publikationen.bibliothek.kit.edu/1000180149/157899948)
was checked for the geometry and numerical settings. This is a source
specification, with no new reproduction claim.

| Setting | Published L-shaped example | Current implementation gap |
|---|---|---|
| Domain | 1 m square envelope, 0.4 m wide left and bottom legs | Existing [L-bracket adaptation](l-bracket-optimized-peaks.md) has a true notch. Its support and load setup must be matched to the source figure before comparison. |
| Boundary data | Top of left leg clamped. Downward 1 N force spread over 0.05 m near the outer end of the inner horizontal edge. | Confirm clipped traction integration and support tags on the inner boundary. A right-end cantilever patch does not reproduce this load. |
| Material and mesh | Plane stress, thickness 1 m, E = 100,000 N/m², ν = 0.3, 200×200 square grid with 25,600 active elements | Existing bracket pilots use different material and mesh settings. |
| Stress | Element-center base-material von Mises stress with density relaxation ε = 0.2. Stress limits exclude padding. | Current cantilever constraints sample KS stress over a region. Match the relaxation, sampling and padding exclusion before comparing utilization. |
| Density mapping | SIMP exponent 3, minimum physical density 1e−9, filter radius 0.015 m, padding of filter-radius width, projection β from 0.1 to 5 | Current bracket and scoped-load examples use different filters, floors and projection schedules. |
| Optimization | Minimize volume with local stress and displacement constraints using augmented Lagrangian and steepest descent. Displacement limits can cover sets of nodes. | The [scoped cantilever](scoped-compression-transverse.md) minimizes compliance with MMA, a regional KS bound and a point displacement constraint. |
| Comparison | Section 4.1 tests stress limit 70 N/m² with vertical displacement limits 0.01 and 0.003 m, and 500 N/m² with 0.003 m. The stress-only comparison reports volume 0.206 and stress utilization 1.005. | No matched numerical result has been produced. The 0.206 value is for the stress-only run. |

The paper's L-shaped example uses a single applied load. Its multiple-load
formulation and the separate compression/transverse examples are distinct
tests. The next source-matching work is to verify boundary integration,
implement the source stress relaxation and nodal constraints, then compare
volume and utilization under the stated projection and padding rules.
Qualification remains subject to the Stage 2 gates.

## Fixed-field setup check

A 20×20 coarse geometry check now uses the source's 40% legs, top clamp,
0.05 m inner-edge segment, −1 N resultant, plane-stress E=100,000 and
ν=0.3. The independent Q1 assembly and native Gmsh reference give
compliance 0.00108827224560 with relative difference 3.06e−12. The native
reference accepts traction intensity, so the check supplies −20 N/m over
the 0.05 m segment. Both free residual and vertical force balance pass.

This verifies the stated geometric and elastic setup for a uniform solid
field. It does not implement the source's local stress relaxation, nodal
displacement constraints, padding, volume objective or augmented Lagrangian.
The source optimization comparison remains open.

[Setup audit](../docs/assets/data/rutsch-source-setup-20261224/rutsch-source-check.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/rutsch_l_bracket_setup.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/rutsch-setup.json
```
