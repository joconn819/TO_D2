# Physical normal speeds for sampled level sets

The 2D level-set update now uses the Hamilton–Jacobi factor
`|∇φ|` in `φ_new = φ − dt (v − λ) |∇φ|`. Centered nodal differences
estimate the gradient, with one-sided differences on the box boundary.
The scalar λ still enforces the sampled area target by bisection.
This supports input contours whose field values have been rescaled.
The update remains an explicit step and requires the caller to choose
a suitably small time step and reinitialize as needed.

The scale-invariance test compares φ and 3.5φ after an area-controlled
step. Both builds pass the level-set and heat/elasticity evolution tests.

The [heat run](../docs/assets/data/levelset-normal-speed-20261224/hj-heat.log)
reduces cut compliance from 1.62604 to 1.57500 in three steps.
The [elasticity run](../docs/assets/data/levelset-normal-speed-20261224/hj-elasticity.log)
reduces it from 38.38165 to 38.21485. Both include independent conformal
reanalysis. Heat's finest conformal recovered balance error remains
1.27%. These pilots use approximate continuum shape directions and
sampled area, so they do not establish convergence of a general contour
optimizer.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
for p in heat elasticity; do
  python3 tools/cmake_build.py build/repo-serial --target implicit_${p}_interface_evolution --parallel 1
  timeout 600s build/repo-serial/projection-bin/implicit_${p}_interface_evolution /tmp/${p}.csv --conformal
done
```
