# 3D fixed-density Q1/Q2 response ladder

## Purpose and scope

This is an internal discretization and solver check for the generated 3D elasticity cantilever and volume-to-sink heat fixture. Each case uses a uniform physical density of 0.4, identity design mapping, assembled deal.II operators, and `SparseDirectUMFPACK`. It performs zero optimization updates. It is not an optimized topology, a literature reproduction, or a mesh-convergence certificate.

Two meshes per physics were selected so Q1 and Q2 have equal analysis DoFs at each rung. The elasticity cantilever is 2×1×1 with E=1, nu=0.3, a fixed x-min face, and a centered negative vertical traction on x-max. The 0.25×0.25 physical y/z traction patch is integrated exactly over each clipped boundary-face intersection; the resultant force is −0.0625 for every mesh. The heat case is a 1×1×1 volume-to-sink cube with uniform unit source and a full x-min sink.

## Results

| Physics | Rung | Q1 cells / DoFs / response | Q2 cells / DoFs / response | Q2 vs Q1 response |
|---|---:|---:|---:|---:|
| Elasticity compliance | coarse | 10³ / 3,993 / 2.288085100 | 5³ / 3,993 / 2.354098811 | +2.88% |
| Elasticity compliance | fine | 16³ / 14,739 / 2.341955574 | 8³ / 14,739 / 2.377005722 | +1.50% |
| Thermal compliance | coarse | 10³ / 1,331 / 5.120426266 | 5³ / 1,331 / 5.133259414 | +0.251% |
| Thermal compliance | fine | 16³ / 4,913 / 5.128246466 | 8³ / 4,913 / 5.133259414 | +0.098% |

The maximum recomputed linear true residual is 6.69e-13. Volume fractions remain 0.4 to roundoff. Across the eight sequential CPU Serial runs, wall times range from 0.26 to 4.72 s and peak RSS from 63.7 to 394.1 MiB. Each run was process-capped at 8 GiB. Heat is nearly unchanged at Q2 between its coarse and fine rungs for this uniform-source/full-face-sink setup; that observation is limited to these selected meshes and does not establish convergence.

## Clipped traction integration and interpretation

The vertical traction is integrated over the exact intersection of the requested 0.25×0.25 face patch with each boundary cell. Partial cells contribute proportionally, so the applied force is −0.0625 on both coarse and fine meshes and for Q1 and Q2. The coarse-to-fine elasticity comparisons therefore use a consistent physical load footprint. The two rungs are still only a limited response ladder, not a convergence certificate; additional refinement and independent reference comparisons remain open.

## Reproduction and archives

Run any archived case with `python3 tools/topd2.py run cases/<case>.json --executable build/repo-serial/topd2`. The archived resolved settings, history, linear-solve trace, timing record, GNU time report, and case are under [`docs/assets/data/3d-q1-q2-fixed-density/`](../docs/assets/data/3d-q1-q2-fixed-density/). See `summary.csv` or `summary.json` for all eight runs. The input cases are in [`cases/`](../cases/). A separate 16×16×32/8×8×16 equal-DoF cantilever rung uses the optimized reference’s narrower 0.20×0.20 patch and is documented in the [refined cantilever report](3d-cantilever-16x16x32-q1-q2.md).
