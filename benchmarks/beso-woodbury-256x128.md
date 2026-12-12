# Filtered BESO finite-variation check · 256×128

## Scope

This refinement rung checks the assembled-Q1 Woodbury finite-variation diagnostic against direct candidate reanalysis on a 256×128 cantilever. It extends the held-out evidence from 64×32 and 128×64 without changing the connected-BESO move ranking or the selected density-weighted sensitivity filter. The diagnostic runs after the ordinary update and does not influence it.

The cantilever uses a centered 20% end-face load patch, full clamp, 40% target volume, linear material interpolation, a 0.075 m filter, 0.2 move limit, 0.2% swap budget, and a 120-update cap. The filter radius, load, initialization, case, and move budget match the archived 256×128 filtered baseline. Eight legal swaps are sampled at updates 31, 41, and 51; update 31 is development data and updates 41 and 51 are held out. The analysis has 66,306 DoFs.

## Held-out agreement

Across 16 held-out swaps, Woodbury agrees with direct reanalysis to a maximum absolute compliance-change error of 9.68e−13 on CPU and 6.66e−13 on CUDA. Both backends have 100% sign agreement, rank correlation 1.000, and zero top-candidate regret. The CPU and CUDA candidate identities match, and their Woodbury estimates differ by at most 2.49e−14.

The held-out Woodbury factorization plus local updates take 11.82 s on CPU, compared with 36.65 s for direct candidate reanalysis, about 3.1× faster for this shortlist. On CUDA-selected design kernels, the corresponding values are 11.71 s and 32.33 s. The sparse FE assembly and state solves remain host-side; CUDA covers Kokkos design operations.

The sequential whole-run resource records show 5:33.57 elapsed and 287,824 KiB peak host RSS on CPU, and 4:54.41 elapsed and 503,232 KiB peak host RSS on CUDA. GNU time reported about 10.4 CPU-seconds per elapsed second on both runs, so these timings use host-default concurrency. The CUDA run also reserves virtual address space for the device runtime; the recorded host RSS is the process's physical-memory measure.

The diagnostic leaves the ordinary design history byte-identical to the archived filtered baseline. CPU and CUDA histories pass the backend parity checker, their final objectives differ by 1.79e−13, and their realized STL files are byte-identical. The density-weighted filter remains unchanged.

## Topology and solid response

The selected 120-update design is still move-bound. At threshold 0.5 it retains 13,107 of 32,768 cells (volume fraction 0.399994), has one four-neighbor component, no islands of ten or fewer cells, and exports a watertight STL with five boundary loops. The independent solid solve uses 28,254 DoFs and returns compliance 2.791184, maximum displacement 13.8172, relative free residual 2.79e−10, and vertical force imbalance 2.92e−12. The p90 member-width proxy is 31 cells (0.24219 m), with about one cell of raster uncertainty.

This establishes another larger-grid estimator check, not an improvement to BESO topology. The finite-variation estimate remains diagnostic-only; the quality gate is still open for convergence and realized member width. Keep the density-weighted filter as the selected reference.

![Density-weighted connected BESO result at 256 by 128](../docs/assets/data/beso-woodbury-256x128/filtered-topology.png)

## Reproduction

Run the CPU and CUDA-design-backend cases sequentially under a 4 GiB address-space cap:

```sh
ulimit -v 4194304
python3 tools/topd2.py run cases/beso-woodbury-256x128.json \
  --executable build/repo-serial/topd2 --backend serial
python3 tools/topd2.py run cases/beso-woodbury-256x128.json \
  --executable build/repo-cuda-host/topd2 --backend cuda \
  --output-dir build/repo-cuda-host/case-runs/beso-woodbury-256x128
python3 benchmarks/summarize_beso_woodbury.py \
  --cpu-prefix build/repo-serial/case-runs/beso-woodbury-256x128/beso-woodbury-256x128-120 \
  --cuda-prefix build/repo-cuda-host/case-runs/beso-woodbury-256x128/beso-woodbury-256x128-120 \
  --output build/repo-serial/case-runs/beso-woodbury-256x128/summary.json
python3 tests/check_backend_parity.py \
  build/repo-serial/case-runs/beso-woodbury-256x128/beso-woodbury-256x128-120.csv \
  build/repo-cuda-host/case-runs/beso-woodbury-256x128/beso-woodbury-256x128-120.csv
```

The compact archive in [`docs/assets/data/beso-woodbury-256x128/`](../docs/assets/data/beso-woodbury-256x128/) contains the resolved cases, histories, optimization and solver records, density fields, realized STL, independent solid response, estimator summary, topology metrics, and resource logs.
