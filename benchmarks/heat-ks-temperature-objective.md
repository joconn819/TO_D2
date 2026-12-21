# Heat KS maximum-temperature objective

Generated 2D and 3D Q1 heat cases can minimize a named-region
`ks_maximum_temperature` objective with MMA and a volume bound. Set a
positive `response.ks_parameter` and specify the region bounds. The
current case interface requires a single load and no additional response
constraints.

The response uses the conservative quadrature KS definition in the
[temperature response report](heat-ks-maximum-temperature.md). Its upper
bound applies to included quadrature samples. The objective and its
adjoint use the same region.

The independent NumPy/SciPy Q1 reference checks initial and final responses,
equilibrium and a centered directional derivative. Three-update Serial and
CUDA pilots use a unit box, unit source, full x-min sink, SIMP p=3 and
conductivity floor 0.001.

| Case | Initial KS | Final KS |
|---|---:|---:|
| 2D, 8×8 | 9.70568 | 8.01649 |
| 3D, 4×4×4 | 9.99220 | 8.55388 |

Final VTU density precision contributes to the small reanalysis differences.
These fixed-budget pilots establish response wiring and derivative checks.
Convergence and continuous temperature maxima remain open.

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_heat_ks_objectives.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/heat-ks
```

Add `--backend cuda` and use the CUDA build for the portable run.
The [archived checks](../docs/assets/data/heat-ks-objectives-20261221/)
include histories and density VTUs.
