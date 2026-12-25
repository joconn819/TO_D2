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

The same check now covers the following fixed-solid grids.

| Grid | Compliance | Relative native difference |
| --- | ---: | ---: |
| [40×40](../docs/assets/data/rutsch-source-setup-20261224/rutsch-setup-40.json) | 0.00110610837335 | 1.40e−11 |
| [80×80](../docs/assets/data/rutsch-source-setup-20261224/rutsch-setup-80.json) | 0.00111312724753 | 5.38e−11 |
| [160×160](../docs/assets/data/rutsch-source-setup-20261224/rutsch-setup-160.json) | 0.00111604242584 | 2.24e−10 |

All grids preserve the 0.05 m segment and −1 N resultant. The finest
independent solve used 206,372 KiB peak RSS under the 4 GiB cap.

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

Use `--grid 40`, `--grid 80` or `--grid 160` for the finer checks.

## Independent relaxed center-stress reference

The [independent stress reference](rutsch_relaxed_stress_reference.py)
implements the source's element-center base-material von Mises stress
multiplied by `rho / (0.2 + 0.8 rho)`, following equations 9–12 of
[Rutsch et al.](https://doi.org/10.1007/s00158-024-03954-0).
The state uses SIMP stiffness proportional to `rho³`. A weighted sum of
local stresses exercises the transpose Jacobian through one adjoint solve,
including the explicit relaxation derivative and the state derivative.
Deterministic nonuniform physical densities are checked by central differences.

The 20², 40², 80² and 160² checks have directional relative errors below
2.8e−6 and state residuals below 2e−11. This reference tests the stress
functional and its derivative. It does not yet provide native local constraints
or the source's augmented-Lagrangian optimizer.

[20](../docs/assets/data/rutsch-relaxed-stress-20261224/grid-20.json)
· [40](../docs/assets/data/rutsch-relaxed-stress-20261224/grid-40.json)
· [80](../docs/assets/data/rutsch-relaxed-stress-20261224/grid-80.json)
· [160](../docs/assets/data/rutsch-relaxed-stress-20261224/grid-160.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/rutsch_relaxed_stress_reference.py --grid 40 --output /tmp/stress.json
```

## Separate-state augmented Lagrangian check

The [two-state reference](rutsch_scoped_al_reference.py) exercises a
volume objective, element-center relaxed stress constraints on a vertical
load, and nodal horizontal displacement constraints on a separate horizontal
load. Each state has its own adjoint. The shared stiffness factorization is
reused for the separate right-hand sides. The load vectors are never added.
The test uses nonzero local multiplier estimates and separately normalized
stress and displacement penalties, following the form of equation 24.

Directional checks on 20²–160² grids agree within 4.2e−7 relative. Both
constraint families are violated at the test field, so their derivative
contributions are exercised. This is a derivative check with an illustrative
second load and selected nodes. It does not reproduce the paper's
optimization trajectory or certify constraint feasibility.

[20](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-20.json)
· [40](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-40.json)
· [80](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-80.json)
· [160](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-160.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/rutsch_scoped_al_reference.py --grid 40 --output /tmp/scoped-al.json
```

The same derivative check now covers an extruded 3D bracket at
[20×20×2](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-20x2.json)
and [40×40×4](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-40x4.json).
The directional errors are below 1.3e−7 and the state residuals below 4e−12.
These are illustrative 3D extensions of the local constraint formulation.

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/rutsch_scoped_al_reference.py --grid 40 --depth 4 --output /tmp/scoped-al-3d.json
```
