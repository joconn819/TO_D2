# Stage 2.C.3: matched 20-update SIMP and RAMP continuation screens

This screen adds a matched 20-update SIMP penalty continuation to the existing RAMP continuation on all four large CPU physics/dimension grids. Each pair uses the same MMA optimizer, mesh, loads, volume target, move limit, robust three-field projection at beta 8, phase-field regularization, filter radius/storage, solver/operator, and thread/resource protocol. The material law and its continuation schedule are the only intended differences.

SIMP exponent p increases linearly from 1 to 3 over the first 12 updates and stays at 3 through update 20. Its paired RAMP case changes q from 0 to 2.4 over the same 12-update schedule and then stays at q=2.4. All cases use CPU Serial, one thread, the large_cpu scale tier, an 8 GiB process address-space cap, and optimization-only output. The SIMP cases were preflighted before any scale run and executed sequentially.

## Results

| Physics · grid | Optimization DoFs | Final response: RAMP / SIMP | Final gray fraction: RAMP / SIMP | SIMP volume | SIMP maximum true residual | SIMP wall / peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| Elasticity · 2D · 512×256 | 263,682 | 3.677990 / 4.071496 | 0.029556 / 0.025833 | 0.400000 | 9.989e-9 | 740.50 s / 209.7 MiB |
| Elasticity · 3D · 64×32×32 | 212,355 | 0.248502 / 0.254725 | 0.169189 / 0.158752 | 0.400000 | 9.973e-9 | 845.30 s / 397.0 MiB |
| Heat · 2D · 512×256 | 131,841 | 2.398833 / 6.210339 | 0.091370 / 0.043533 | 0.400000 | 5.097e-9 | 142.97 s / 147.5 MiB |
| Heat · 3D · 40³ | 68,921 | 4.162085 / 22.097257 | 0.255500 / 0.186688 | 0.400000 | 9.742e-9 | 450.21 s / 121.1 MiB |

Every run completed 20 updates, met the 0.001 volume tolerance, and remained at the 0.1 move limit at its iteration cap. The final material parameter was reached at update 12 in each continuation. These fixed-budget runs compare two different material interpolation laws; response magnitudes are not a direct optimizer or physics ranking. Each final response is reported only with its material law, and the early objective histories change mapping during continuation. Neither law is shown to have converged, and no topology-quality claim is made.

The charts normalize each method's objective by its own initial value. They show the path through continuation, not same-model response parity.

## Reproduction and archive

The exact cases are [`cases/c3-simp-continuation-20-mma-*.json`](../cases/). The run manifests, resolved settings, histories, solve traces, summaries, timing, and GNU time outputs are in [`docs/assets/data/scale-option-probes-c3/simp-continuation-20/`](../docs/assets/data/scale-option-probes-c3/simp-continuation-20/). Paired RAMP artifacts remain in [`docs/assets/data/scale-option-probes-c3/ramp-continuation-20/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20/).
