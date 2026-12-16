# Conformal reanalysis of implicit holes

The cellwise triangulator follows the straight interface segments of each
sampled cut cell. Shared crossings have shared vertices. It supports closed
holes and disconnected components. It rejects unresolved cuts and nodal
contacts. The heat reanalysis entry point requires contours inside the
background box and applies zero temperature on every boundary.

## Fixed geometry

The heat check uses an annulus with radii 0.72 and 0.21, seeded inside an
off-center disk, and a separate pair of disks. Conductivity is one and the
source is four. The annulus compliance is
`q²π/(8k) [R⁴ − r⁴ − (R² − r²)²/log(R/r)]`. The two disk values add.
The mesh check verifies edge incidence, boundary degree, component count and
Euler characteristic. At 257 nodes per axis, relative compliance errors are
0.0002993 for the annulus and 0.0004418 for the disks.

The elasticity check uses the same seeded annulus with zero displacement on
both boundaries. The manufactured displacement is `(f, 0)`, where
`f = (R² − r²)(r² − r₀²)`. The body force follows from the isotropic
Navier operator with Lamé parameters both equal to one. The relative
displacement L2 errors at 65, 129 and 257 nodes are 0.0098654, 0.0026317
and 0.0006793. The polygon boundaries approximate the analytic circles.

## Heat interface evolution

The hole evolution benchmark uses Nitsche flux shape speeds, area correction,
redistancing and a decreasing compliance line search. The conformal heat
solve reanalyzes the initial and final fields on the same polygon geometry.
See the archived output for the accepted steps and refinement results.

## Reproduction

```sh
ulimit -v 4194304
cmake -S . -B build/repo-serial
python3 tools/cmake_build.py build/repo-serial --target implicit_heat_holes_conformal implicit_elasticity_holes_conformal implicit_heat_holes_evolution --parallel 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
for n in 65 129 257; do
  build/repo-serial/projection-bin/implicit_heat_holes_conformal "$n"
  build/repo-serial/projection-bin/implicit_elasticity_holes_conformal "$n"
done
build/repo-serial/projection-bin/implicit_heat_holes_evolution
```

The mesh follows the sampled polygon. These checks do not establish an
exact derivative of the discrete cut operator or convergence of the
interface optimizer.

The [run archive](../docs/assets/data/implicit-holes-conformal-20261216/)
records three accepted heat steps. Cut compliance decreases from 2.04212
to 1.98177. Sampled area changes from 1.48996 to 1.49029. The level 2
conformal solve uses 15,528 DoFs and decreases from 2.06958 to 2.00890.
Its final compliance differs from the cut result by 1.37%. The five
focused CTests pass. The mesh also checks connected and disconnected
saddle cuts and rejects an unresolved nodal contact.
