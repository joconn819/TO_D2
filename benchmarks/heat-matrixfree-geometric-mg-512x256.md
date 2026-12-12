# Matrix-free geometric multigrid for 2D heat · 512×256

## Result

A selectable geometric multigrid (MG) preconditioner is now implemented for Q1 heat solves using the matrix-free operator. This first supported slice is a generated 2D rectangle with `nx = 2 × ny`, power-of-two `ny >= 2`, and CG. The hierarchy is built from a 2×1 coarse mesh; the scalar conductivity on each coarse cell is the average of its active descendants. MG smooths with diagonal Chebyshev and solves its coarsest level directly.

The regression uses a centered localized sink on the left boundary, spatially varying cell conductivity, and an interior mean-temperature response. It compares assembled direct and matrix-free MG values for thermal compliance, mean temperature, the adjoint, and cell conductivity sensitivities. CPU Serial and CUDA-design test modes pass. The CUDA mode still uses the CPU finite-element operator and state solve; only the Kokkos design work runs on CUDA.

## Matched scale comparison

Both cases use the same 512×256 Q1 heat problem, MMA, SIMP p=3, a two-field density filter with on-the-fly storage, target volume 0.4, 20 updates, and a `5e-9` true-residual tolerance. The baseline uses matrix-free CG-Jacobi. The MG run explicitly limits deal.II, OpenMP, and Kokkos to one thread; GNU time reports 99% CPU use. Each row below is a single run, not a repeated timing study.

| Metric | Matrix-free CG-Jacobi | Matrix-free CG + geometric MG |
| --- | ---: | ---: |
| Optimization DoFs | 131,841 | 131,841 |
| Objective, update 0 → 20 | 63.6502069102 → 9.4431524521 | 63.6502069102 → 9.4431524523 |
| Maximum objective-history difference | — | 2.45×10⁻⁹ |
| Maximum volume-history difference | — | 1.34×10⁻¹⁴ |
| State solves | 21 | 21 |
| Total CG iterations | 23,037 | 207 |
| Mean / maximum iterations per solve | 1,097 / 1,222 | 9.86 / 13 |
| Maximum recomputed relative residual | 4.99×10⁻⁹ | 5.00×10⁻⁹ |
| Optimization-call time | 478.30 s | 23.27 s |
| Whole-app wall time | 478.47 s | 23.43 s |
| Peak host RSS | 139,706,368 B (133.2 MiB) | 208,080,896 B (198.4 MiB) |
| Summed MG setup / apply time | 0.005 / 3.125 s | 3.648 / 6.937 s |

This run used 99.1% fewer CG iterations and completed about 20.4× faster, with about 49% higher peak host memory. The total wall time stays well below the large-CPU tier's one-hour budget and the observed peak RSS is far below the 4 GiB process cap used for the run. The setup and apply times are sums over the 21 recorded state solves.

The final objective and volume histories agree closely, but this is not a convergence result: both cases stopped at the 20-update limit with maximum design change 0.1, equal to the move limit. The final gray fraction is 0.403656. No solid realization or solid-only reanalysis was requested for this heat case.

## Scope and next work

Geometric MG is not yet a general heat preconditioner. Case preflight rejects Q2, imported meshes, 3D, non-CG solvers, and generated grids outside the stated 2:1 dyadic contract. The large result verifies this one scale point and does not establish mesh-independent convergence. Next, broaden mesh support only with direct-reference and localized-boundary tests, then assess larger refinement levels and response-constrained/adjoint cases. Keep the existing 3D elasticity MG path separate; this implementation does not qualify 3D heat.

## Reproduction

The exact case is [`cases/mma-heat-512x256-matrix-free-geometric-mg-20-update.json`](../cases/mma-heat-512x256-matrix-free-geometric-mg-20-update.json). Build with one job under a memory cap, then run the optimization-only measurement with the recorded single-thread environment:

```bash
python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  cmake --build build/repo-serial --target topd2 -j1

env DEAL_II_NUM_THREADS=1 OMP_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  TBB_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  python3 tools/scale_runner.py run \
  cases/mma-heat-512x256-matrix-free-geometric-mg-20-update.json \
  --executable build/repo-serial/topd2 \
  --run-id mma-heat-512x256-mg-one-thread \
  --tier large_cpu --output-dir build/heat-mg-512x256-one-thread \
  --output-cadence optimization_only \
  --manifest-output build/heat-mg-512x256-one-thread/manifest.json
```

The final field in the gallery was written by a separate normal-output run with the same checked-in case. Its history differs from the one-thread performance run by at most 1.36×10⁻¹³ in objective; the normal-output run is not used for the timing or memory comparison.

## Archived records

- [Case and archive notes](../docs/assets/data/heat-matrixfree-geometric-mg-512x256/README.md)
- [Final density image](../docs/assets/data/heat-matrixfree-geometric-mg-512x256/density-preview.png)
- [One-thread optimization-only manifest](../docs/assets/data/heat-matrixfree-geometric-mg-512x256/optimization-only/scale-manifest.json)
- [One-thread state-solve trace](../docs/assets/data/heat-matrixfree-geometric-mg-512x256/optimization-only/run/mma-heat-512x256-matrix-free-geometric-mg-20-update.linear-solves.csv)
- [Normal-output manifest and VTU](../docs/assets/data/heat-matrixfree-geometric-mg-512x256/final-field/scale-manifest.json)
- [Existing CG-Jacobi baseline records](../docs/assets/data/mma-heat-512x256-matrix-free-20-update/scale-manifest.json)
