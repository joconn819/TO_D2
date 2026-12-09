# Stage 2.D.1–2.D.2: versioned MMA restart checkpoints

This checkpoint path covers 2D single-load elasticity cantilevers with MMA and RAMP, without projection or regularization. It writes after completed outer updates and restores the design, MMA's adaptive asymptotes and two prior designs, update position, continuation-dependent history, initial response, and prior solver trace. Finite-element matrices and solver/preconditioner objects are rebuilt; the response at the restored design is reevaluated before optimization continues.

## Checkpoint identity and compatibility

The binary format has a magic value, schema version, byte-order marker, case identity, mesh dimensions, completed update count, objective history, linear-solve trace, density design, and all four MMA state vectors. Writes go to a temporary file and atomically rename into place. The case identity is SHA-256 over the resolved physical and numerical settings. It omits only the output paths/name and requested total iteration budget, so a larger budget can continue the same continuation schedule. A changed physical width is rejected before any PDE solve or optimization output. Unknown schema versions and malformed state are rejected as well.

The case runner exposes `--checkpoint-file`, `--resume-from`, and `--checkpoint-every`. The scale runner exposes the same controls and records whether checkpointing was enabled, its interval, whether the run resumed, and the checkpoint artifact size in its manifest.

## Interrupted-run evidence

The checked case is an 80×40 grid (3,200 design variables, 6,642 measured optimization DoFs), target volume 0.4, centered 20% free-face traction, 0.15 physical density-filter radius, MMA, and RAMP continuation from q=0 to q=2.4 over 12 updates. It uses assembled `SparseDirectUMFPACK`, a 0.1 move limit, one pinned thread, and a 20-update budget. The process was terminated after update 5 with a complete checkpoint, then resumed to update 20.

| Backend | Initial → final compliance | Final volume | Gray fraction | Full-run loop time | Peak host RSS |
|---|---:|---:|---:|---:|---:|
| CPU Serial | 3.513771839808 → 3.928191846621 | 0.400000000000 | 0.714375 | 0.934 s | 86,519,808 B |
| CUDA design kernels | 3.513771839815 → 3.928191846620 | 0.400000000000 | 0.714375 | 0.930 s | 301,080,576 B |

The run stopped at its 20-update cap with maximum design change 0.1; this validates recovery, not optimization convergence. CPU resumed history and solver trace match the uninterrupted run exactly. CUDA resumed objective history differs by at most 3.53e-12, and its solver residual trace differs by at most 8.69e-14. In both backends, the density VTU values match after disregarding deal.II's generated timestamp. CPU/CUDA response histories also agree to near roundoff. CUDA runs Kokkos design kernels on the GPU; the deal.II elasticity assembly and direct PDE solves remain CPU-side.

A second scale-runner invocation resumed from the update-5 checkpoint and recorded `enabled=true`, `schema_version=1`, `every_updates=2`, `resumed=true`, and the 130,589-byte final checkpoint. An incompatible case with a 1% wider domain returned `restart checkpoint case identity mismatch` and wrote no CSV history.

## Reproduction and archives

Run the focused CPU and CUDA integration checks with:

```sh
ctest --test-dir build/repo-serial -R '^optimization_restart_checkpoint$' --output-on-failure
ctest --test-dir build/repo-cuda-host -R '^optimization_restart_checkpoint_cuda$' --output-on-failure
```

The test terminates the running 20-update process when its update-5 checkpoint appears, resumes from that saved file, compares histories/responses/solver traces/density values with an uninterrupted run, checks pre-solve identity rejection, and verifies fresh and resumed scale-manifest records.

- [CPU checkpoint and run artifacts](../docs/assets/data/restart-checkpoint-mma-ramp-2d/cpu/)
- [CUDA checkpoint and run artifacts](../docs/assets/data/restart-checkpoint-mma-ramp-2d/cuda/)
- [Checked 80×40 case](../cases/restart-checkpoint-cantilever-2d.json)
- [CPU scale-runner manifest](../docs/assets/data/restart-checkpoint-mma-ramp-2d/cpu/scale-runner-resumed-manifest.json)
- [CUDA scale-runner manifest](../docs/assets/data/restart-checkpoint-mma-ramp-2d/cuda/scale-runner-resumed-manifest.json)

The checkpoint is currently restricted to this 2D elasticity/MMA/RAMP slice. OC, BESO, heat, 3D, SAND, projection, regularization, and mesh-transfer checkpoints remain unsupported and are rejected or still planned.
