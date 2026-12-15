# Stage 2.C.3 density mapping probes

Twenty four-update MMA probes cover identity, one-field sensitivity, two-field density, and single projection with fixed and continued beta. All four large physics/dimension grids use fixed SIMP p=3 and no regularization. The existing robust-projection screen completes the mapping family. All probes ran sequentially with one thread and a 4 GiB address-space cap.

| Run | Final objective | Max true residual | Peak RSS MiB | Wall s |
|---|---:|---:|---:|---:|
| c3-map-density-elasticity-2d | 8.644893 | 9.993e-09 | 206.1 | 56.1 |
| c3-map-density-elasticity-3d | 0.365769 | 9.911e-09 | 398.5 | 70.4 |
| c3-map-density-heat-2d | 3.728089 | 5.114e-09 | 146.8 | 10.8 |
| c3-map-density-heat-3d | 3.009687 | 9.788e-09 | 122.0 | 15.3 |
| c3-map-identity-elasticity-2d | 8.632698 | 9.961e-09 | 205.7 | 55.2 |
| c3-map-identity-elasticity-3d | 0.3335402 | 9.995e-09 | 398.3 | 67.5 |
| c3-map-identity-heat-2d | 3.726926 | 5.109e-09 | 146.0 | 9.8 |
| c3-map-identity-heat-3d | 2.95244 | 2.36e-13 | 119.9 | 6.3 |
| c3-map-sensitivity-elasticity-2d | 8.639754 | 9.961e-09 | 206.2 | 55.7 |
| c3-map-sensitivity-elasticity-3d | 0.3539321 | 9.855e-09 | 399.1 | 67.6 |
| c3-map-sensitivity-heat-2d | 3.727819 | 5.109e-09 | 146.9 | 9.9 |
| c3-map-sensitivity-heat-3d | 3.020171 | 9.424e-09 | 120.4 | 12.1 |
| c3-map-single-continued-elasticity-2d | 7.415071 | 9.962e-09 | 210.2 | 129.8 |
| c3-map-single-continued-elasticity-3d | 0.2335519 | 9.668e-09 | 400.9 | 172.0 |
| c3-map-single-continued-heat-2d | 3.596825 | 5.107e-09 | 149.2 | 33.4 |
| c3-map-single-continued-heat-3d | 4.031878 | 9.735e-09 | 122.6 | 100.1 |
| c3-map-single-fixed-elasticity-2d | 7.107624 | 9.961e-09 | 210.6 | 133.3 |
| c3-map-single-fixed-elasticity-3d | 0.2588109 | 9.789e-09 | 400.9 | 172.8 |
| c3-map-single-fixed-heat-2d | 3.409943 | 5.108e-09 | 149.6 | 33.4 |
| c3-map-single-fixed-heat-3d | 4.194241 | 9.243e-09 | 123.2 | 100.2 |

All 20 passed the 1e−8 residual and 0.001 volume gates and stopped at the update limit. Projection continuation runs from beta 1 to 8 over three updates. Different mappings define different physical fields, so these objectives do not establish a common optimum.

Run each input in `cases/c3-mapping/` sequentially with `tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --run-id NAME --tier large_cpu --output-dir FRESH/NAME --output-cadence optimization_only --manifest-output FRESH/NAME/scale-manifest.json`. Set `ulimit -v 4194304` and `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1`. The archive contains the manifests, resolved cases, histories, timing and GNU time logs.
