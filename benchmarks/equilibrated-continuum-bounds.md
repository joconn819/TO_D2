# Equilibrated continuum bounds

These independent studies bracket compliance for fixed, positive,
piecewise-constant isotropic coefficients on rectangles and boxes.
They provide bounds for the stated loads and boundary conditions.
They do not establish convergence of an optimized design.

## Heat with a uniform source

Temperature is zero on the x-min face and the other faces are insulated.
For source s and length L, the straight flux q0 = (s(x−L), 0, 0)
has divergence s and zero normal flux on insulated faces. Add the curl
of a continuous vector potential that vanishes on the boundary.
In 2D this is a scalar stream function. The correction has zero
divergence and continuous normal trace across element interfaces.
The 3D construction uses two vector-potential components.

For conductivity k, the complementary energy ∫|q|²/k is an upper
bound on J = ∫k|∇T|². This follows by integration by parts and
Cauchy–Schwarz. A conforming Galerkin temperature gives the lower
bound J_h. The difference between upper and lower bounds also bounds
the squared energy error of that temperature. The potential coefficients
minimize the upper bound within the chosen Q1 space.

The study checks analytic uniform and layered solutions, nested bounds,
and inclusion and saved optimized-density fields. On the finest 2D
inclusion grid the bracket is [0.410946, 0.411592]. The corresponding
3D bracket is [0.337020, 0.337945]. The optimized-density brackets
are wider. [Heat results](../docs/assets/data/equilibrated-bounds-20261224/heat.json)

## Elasticity with tapered end shear

The independent elastic fixture uses a left clamp and right-face shear
t(y) = −4(y/H)(1−y/H), uniform in depth. It differs from the native
constant or clipped traction cases. All other faces are traction free.
A statically admissible stress has σxx = (L−x)t'(y), σxy = t(y),
and all remaining components zero. Its divergence vanishes, and
its prescribed tractions match the fixture.

Add the Airy stress (Φyy, Φxx, −Φxy) in the xx, yy and xy components.
The basis Φ = (1−x/L)²(y/H)²(1−y/H)² times polynomials has zero
traction on the prescribed-traction faces. The same in-plane stress
is admissible in the extruded 3D domain. The complementary energy
∫σ:C⁻¹:σ is an upper bound on compliance. The code uses the plane-strain
constitutive matrix in 2D and the full isotropic matrix in 3D.
It minimizes the bound over nested polynomial spaces and checks
equilibrium, traction and load resultant.

The 2D inclusion bracket at the finest tested grid and degree two is
[15.900254, 18.850765]. The 3D bracket is [16.867067, 20.213875].
The gap remains substantial for this stress space. These bounds
do not cover the native clipped-load cantilever or arbitrary geometry.
[Elasticity results](../docs/assets/data/equilibrated-bounds-20261224/elasticity.json)

## Reproduce

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
$PY benchmarks/heat_equilibrated_bound.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/heat-bounds.json
$PY benchmarks/elastic_equilibrated_bound.py --output /tmp/elastic-bounds.json
```
