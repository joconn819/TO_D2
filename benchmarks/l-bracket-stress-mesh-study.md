# L-bracket fixed-density stress mesh study

The independent plane-stress 2D and 3D reference was evaluated on uniform
physical densities 1.0 and 0.4. It uses Q1 elements, the same physical stress
sampling exclusions on every mesh, and a volume-normalized log-mean-exp
response with parameter 2. Each run passed the constrained equilibrium and
vertical-force balance checks. The two uniform densities give the same stress
response to numerical precision, as expected when the whole linear-elastic
modulus field is scaled uniformly.

| Dimension | Mesh | Samples | KS stress at density 0.4 | Sampled maximum | Compliance | Free residual |
|---|---:|---:|---:|---:|---:|---:|
| 2D | 20×20 | 904 | 27.26576 | 29.47599 | 1678.0302 | 6.34e−13 |
| 2D | 40×40 | 3,616 | 27.82750 | 30.38038 | 1704.9234 | 1.36e−12 |
| 2D | 80×80 | 14,484 | 27.97172 | 30.77369 | 1715.5085 | 4.82e−12 |
| 2D | 160×160 | 57,967 | 28.00211 | 30.98779 | 1719.9082 | 1.42e−11 |
| 2D | 320×320 | 231,879 | 28.00777 | 31.09309 | 1721.8206 | 4.10e−11 |
| 3D | 20×20×2 | 3,616 | 145.19957 | 148.74055 | 8335.0988 | 8.34e−13 |
| 3D | 40×40×4 | 28,928 | 149.73019 | 153.92114 | 8485.2574 | 3.33e−12 |
| 3D | 60×60×6 | 97,824 | 150.73501 | 155.23485 | 8525.6615 | 6.69e−12 |

The 2D KS response changes 0.020% from 160² to 320²; its sampled maximum
changes 0.34%. In 3D the 40×40×4 to 60×60×6 changes are 0.67% for KS and
0.85% for the sampled maximum. The 3D sequence is trending toward a limit but
needs at least one finer rung. The KS response remains below the maximum over
the sampled points, so it is not a bound on that maximum. The exclusions near
the reentrant corner and loaded boundary also mean these results do not
qualify stress at those singular regions.

This is a fixed-design check of the reference measure and FE stress sampling,
not mesh convergence of optimized topologies and not native-app 3D stress
constraint qualification. The native 2D Gmsh path now offers an explicit
volume-normalized log-mean-exp aggregation, and both 20×20 and 40×40 cases use
the same calibrated physical bound. It does not conservatively bound the
sampled peak. Optimized-design refinement, a finer 3D rung, and 3D
realized-solid stress checks remain open. The separate fixed-geometry 3D
case runner also uses the normalized aggregation on its 20×20×2 and
40×40×4 optimization cases. The low-level 3D evaluator retains its
conservative unnormalized KS response.

The reproducible runner and results are archived in
[`l-bracket-stress-mesh-20261216`](../docs/assets/data/l-bracket-stress-mesh-20261216/uniform-density.json).
Run it with SciPy and NumPy installed, one BLAS thread, and the repository's
4 GiB process cap:

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/l_bracket_stress_mesh_study.py --output /tmp/l-bracket-uniform-density.json
```
