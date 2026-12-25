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
