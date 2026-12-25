# Equilibrated bound for clipped end shear

This construction covers a rectangular cantilever with a constant vertical
traction on an interior y interval of the x-max face. In 3D the load may
also be restricted to a z interval. The left face is clamped and all
remaining faces are traction free. The material is isotropic with fixed
Poisson ratio and positive piecewise-constant stiffness.

## Construction

Let s = L−x and let f(y) be the integral of the prescribed step traction.
Convolve f with the compact kernel K(r) = 15(1−r²)²/16 on [−1,1],
using width c s. Write the result as f_s(y) and define the Airy potential
Φ(x,y) = s f_s(y). The stress components are

```
σxx = Φyy
σyy = Φxx
σxy = −Φxy
```

The stress is divergence free. The smoothing width stays inside the free
horizontal faces, where the traction vanishes. On the loaded face, the
weak traction trace is the prescribed step. The bounded stress near the
patch edges has a narrowing transition as s approaches zero. In 3D all
components involving z are zero. Multiplying the in-plane stress by the
indicator of the loaded z interval preserves equilibrium and normal
traction across the z interfaces.

A polynomial Airy correction with zero prescribed-face traction
minimizes the complementary energy within that space. The script integrates
σ:C⁻¹:σ for the upper compliance bound and solves a
conforming Q1 problem for the lower bound. It checks stress equilibrium,
side tractions, resultant, residual and the bracket. Integration uses
piecewise Gaussian quadrature in y and adaptive quadrature in x.
The reported quadrature error is a numerical estimate.

## Results

The archived 12×6×6 prismatic final density gives a Q1 lower bound
of 0.23855973, matching the independent archived response. The corrected
stress upper bound is 4.08128 at degree two, down from 16.20917 for the base
field. Degree four reduces it to 2.00702 and degree six to 1.24849.
The bound is still loose and cannot establish
mesh convergence or qualify a stress constraint. Improving the stress
reconstruction remains open.

[Degree-two results](../docs/assets/data/equilibrated-bounds-20261224/clipped-traction.json)
· [Degree-four results](../docs/assets/data/equilibrated-bounds-20261224/clipped-traction-degree4.json)
· [Degree-six results](../docs/assets/data/equilibrated-bounds-20261224/clipped-traction-degree6.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/clipped_traction_bound.py --output /tmp/clipped-traction.json
```

Use `--degree 4` or `--degree 6` for higher-degree corrections. The script
uses shifted Legendre polynomials to span the Airy space.

## Locally supported reconstruction

The [spline study](clipped_spline_bound.py) adds tensor-product cubic
B-spline Airy potentials. Boundary basis functions are removed to preserve
the prescribed traction on the loaded and free faces. In 3D the correction
is restricted to the same depth interval as the base stress, with zero
traction across the depth interfaces. The script checks equilibrium and
boundary traction for both dimensions, the complementary minimization
residual, and the numerical integration estimate.

For the archived 12×6×6 field, the lower bound remains 0.23855973.

| Spans per direction | Basis functions | Upper bound |
| --- | ---: | ---: |
| [4](../docs/assets/data/equilibrated-bounds-20261224/clipped-spline-4.json) | 15 | 4.39898 |
| [8](../docs/assets/data/equilibrated-bounds-20261224/clipped-spline-8.json) | 63 | 0.96313 |
| [12](../docs/assets/data/equilibrated-bounds-20261224/clipped-spline-12.json) | 143 | 0.73351 |
| [16](../docs/assets/data/equilibrated-bounds-20261224/clipped-spline-16.json) | 255 | 0.70115 |
| [24](../docs/assets/data/equilibrated-bounds-20261224/clipped-spline-24.json) | 575 | 0.61828 |
| [32](../docs/assets/data/equilibrated-bounds-20261224/clipped-spline-32.json) | 1023 | 0.57779 |

The sparse implementation assembles only locally supported spline functions.
Its five-point integration reproduced the earlier dense 16-span result
within 3e−14. Seven-point integration now integrates the squared degree-six
base stress exactly in y. All six span counts were recomputed. The base
energy agrees across partitions within 3e−14. The corrected 16-span upper
estimate is 0.70114707. The 24 and 32 span runs took 13.1 and 30.3 seconds
and peaked at 120,960 and 150,676 KiB. Adaptive quadrature in x remains
a numerical estimate rather than a rigorous integration error bound.

The remaining gap is substantial. These bounds apply to the fixed archived
density and do not establish mesh or optimized-design convergence. The
quadrature estimate is numerical.

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/clipped_spline_bound.py --spans 16 --output /tmp/clipped-spline-16.json
```

## Nested primal lower bounds

The [primal ladder](clipped_primal_ladder.py) subdivides each archived
cell in all three directions while retaining its material coefficient and
integrating the same clipped traction. The conforming Q1 lower bound rises
from 0.23855973 on 12×6×6 to 0.24830415 on 24×12×12. The refined free
residual is 2.38e−13. The 16-span stress upper bound remains 0.70113798,
leaving a gap of 0.45283382. This is a fixed-density comparison.

[Primal ladder data](../docs/assets/data/equilibrated-bounds-20261224/clipped-primal-ladder.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/clipped_primal_ladder.py --output /tmp/clipped-primal-ladder.json
```

## Further nested primal refinement

The independent sparse-CG reference now repeats the 24×12×12 lower bound
and refines the same piecewise-constant density to 48×24×24. Exact clipped
traction preserves the −0.04 resultant. The lower bound increases from
0.24830415 to 0.25240705 (1.65%), while the 16-span stress upper bound
remains 0.70113798. The remaining gap is 0.44873093. The refined solve uses
90,000 free DoFs, 315 CG iterations, a 4.26e−11 free residual and
880,240 KiB peak RSS. Force and moment imbalance checks pass. This
fixed-field result does not establish optimized-design convergence.

[Refinement summary](../docs/assets/data/clipped-primal-refinement-20261224/summary.json)
· [Coarse repeat](../docs/assets/data/clipped-primal-refinement-20261224/clipped-primal-2.json)
· [Fine solve](../docs/assets/data/clipped-primal-refinement-20261224/clipped-primal-4.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
timeout 300 build/reference-venv/bin/python benchmarks/clipped_primal_refinement.py \
  --factor 2 --output /tmp/clipped-primal-2.json
timeout 600 build/reference-venv/bin/python benchmarks/clipped_primal_refinement.py \
  --factor 4 --output /tmp/clipped-primal-4.json
```

## Rectangular vector traction

The [vector extension](clipped_vector_bound.py) combines an axial stress
constant along the beam with two rotated copies of the transverse Airy field.
Each transverse field is restricted to the other transverse patch interval.
Its traction across that interval's internal interfaces is zero, preserving
weak equilibrium. The loaded face receives the requested vector traction.
The construction requires an interior rectangular patch on a box, isotropic
elasticity and positive piecewise-constant stiffness.

| 3D traction | Q1 lower | Base stress upper |
| --- | ---: | ---: |
| Vertical (0, −1, 0) | 0.238560 | 16.209167 |
| Axial (−0.5, 0, 0) | 0.007360 | 0.243913 |
| Combined (−0.5, −1, 0.25) | 0.299647 | 21.139306 |

The vertical result matches the earlier base field and the axial energy
matches direct integration. Separate 2D checks compare the vertical field
with the scalar implementation and evaluate an axial/transverse vector.
Finite-difference equilibrium and free-face traction checks pass. The
combined load is an additional bound test. Each row is a separate state.
The upper estimates remain loose and quadrature is numerical. This does
not establish general clipped-load or adaptive optimized convergence.

[Results](../docs/assets/data/equilibrated-bounds-20261224/clipped-vector.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/clipped_vector_bound.py --output /tmp/clipped-vector.json
```
