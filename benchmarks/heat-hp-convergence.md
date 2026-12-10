# Fixed-density square heat h/p response ladder

## Frozen problem

This study is an analysis-discretization check for the repository's `uniform_square_center_sink` problem. That case is a Dirker–Meyer-inspired adaptation, not a reproduction. Every solve uses the same 1×1 square, unit uniform volumetric source, centered 5%-width zero-temperature sink on the left edge, insulated remaining boundary, thermal-compliance response, and full-density homogeneous material. The density is held at 1.0, SIMP is linear (p=1), and the design mapping is identity. There are zero optimization updates; the only changing variables are mesh spacing and Q1/Q2 polynomial order.

Each solve used CPU Serial, assembled `SparseDirectUMFPACK`, one application thread, requested relative tolerance 1e-10, and a per-process 8 GiB virtual-address-space cap. The three Q1/Q2 pairs have equal analysis DoFs. True residuals were recomputed from the constrained system.

## Results

| FE order | Mesh | Analysis DoFs | Thermal compliance | True residual | App wall (s) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| Q1 | 40×40 | 1,681 | 1.0823048337 | 5.53e-13 | 0.18 | 61.9 |
| Q2 | 20×20 | 1,681 | 0.9036580491 | 8.52e-13 | 0.18 | 61.8 |
| Q1 | 80×80 | 6,561 | 1.1119451521 | 2.25e-12 | 0.21 | 70.6 |
| Q2 | 40×40 | 6,561 | 1.1231866263 | 4.22e-12 | 0.20 | 71.9 |
| Q1 | 160×160 | 25,921 | 1.1274918337 | 9.09e-12 | 0.33 | 108.1 |
| Q2 | 80×80 | 25,921 | 1.1331925357 | 1.72e-11 | 0.33 | 112.3 |

The response increases on each refined sequence. The equal-DoF Q2 values differ from Q1 by -16.51%, +1.01%, and +0.51% from coarse to fine. In particular, Q2 20×20 is strongly pre-asymptotic: the 5% sink spans one quadratic element. The two finer pairs are much closer, but the finest Q1 and Q2 sequences still move by 1.40% and 0.89% from the preceding rung. This is useful response-convergence evidence, not a proof of an exact response or an optimized-topology comparison.

All six runs completed in 0.18–0.33 s with peak resident memory of 61.8–112.3 MiB. Every direct solve's recomputed true residual is below 1.8e-11. The uniform full-density design isolates PDE h/p error; it says nothing about filter transfer, optimization convergence, or realized topology.

![Thermal compliance versus analysis degrees of freedom for Q1 and Q2](../docs/assets/data/heat-hp-convergence/thermal-compliance-vs-analysis-dofs.svg)

## Reproduction and artifacts

The six case files are [`cases/heat-hp-q1-40x40.json`](../cases/heat-hp-q1-40x40.json), [`cases/heat-hp-q1-80x80.json`](../cases/heat-hp-q1-80x80.json), [`cases/heat-hp-q1-160x160.json`](../cases/heat-hp-q1-160x160.json), [`cases/heat-hp-q2-20x20.json`](../cases/heat-hp-q2-20x20.json), [`cases/heat-hp-q2-40x40.json`](../cases/heat-hp-q2-40x40.json), and [`cases/heat-hp-q2-80x80.json`](../cases/heat-hp-q2-80x80.json). Run all six sequentially from the repository root:

```sh
mkdir -p build/heat-hp-convergence/manifests
ulimit -v 8388608
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for case in cases/heat-hp-q1-40x40.json cases/heat-hp-q2-20x20.json \
            cases/heat-hp-q1-80x80.json cases/heat-hp-q2-40x40.json \
            cases/heat-hp-q1-160x160.json cases/heat-hp-q2-80x80.json; do
  id=$(basename "$case" .json)
  python3 tools/scale_runner.py run "$case" \
    --executable build/repo-serial/topd2 \
    --run-id "$id" --tier reference \
    --output-dir results/heat-hp-convergence \
    --manifest-output "build/heat-hp-convergence/manifests/$id.json" \
    --output-cadence optimization_only || exit 1
done
```

Each run's archived folder under [`docs/assets/data/heat-hp-convergence/`](../docs/assets/data/heat-hp-convergence/) contains the input, resolved settings, scale manifest, objective history, solver trace, timing, and GNU time resource report. The chart can be regenerated with:

```sh
python3 tools/render_heat_hp_convergence.py \
  --manifest-dir docs/assets/data/heat-hp-convergence \
  --output docs/assets/data/heat-hp-convergence/thermal-compliance-vs-analysis-dofs.svg
```

## Next

Continue task 2.D.3 by implementing MBB-specific threshold realization and plane-stress solid reanalysis, then compare optimized and realized half-MBB designs across the existing resolutions. Repeat representative heat and elasticity ladders in 3D. The heat source/sink adaptation still needs an independent optimized-design reference before it counts as an academic benchmark.
