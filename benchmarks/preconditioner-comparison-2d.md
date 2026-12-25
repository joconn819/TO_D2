# Matched preconditioner comparison · 2D elasticity

Roadmap task [2.B.3](https://joconn819.github.io/TO_D2/plan.html#task-2-b-3) compares the current assembled NAND elasticity solvers on the same cantilever, with a direct reference on a small mesh and a bounded 512×256 probe. All large probes used one CPU Serial thread, the same centered 20% edge load, 0.4 volume target, density filter, OC/SIMP settings, 1e-8 relative tolerance, and 3,000 linear-iteration cap. Only the solver/preconditioner changed. The build used a CUDA-enabled executable, but the runs selected CPU Serial; finite-element assembly and solves remain CPU work.

## Small direct-reference parity

The 8×4 fixed-uniform-density elasticity case has 90 optimization degrees of freedom. Direct SparseDirectUMFPACK, unpreconditioned CG, Jacobi-CG, and SSOR-CG all report compliance 127.2118414079 (maximum spread 2.7e-12) at volume 0.4. The three iterative paths converged in 45, 40, and 27 iterations, respectively. Their recomputed constrained-system relative residuals were 2.98e-12, 1.39e-11, and 4.00e-11. Each method completed under the CPU and CUDA-enabled test suites; CUDA here exercises the Kokkos design kernels, while the FE solve remains host-side.

## Matched 512×256 two-update probe

| Assembled method | Status | Iterations across 3 state evaluations | Max true relative residual | Preconditioner setup / apply | Wall | Peak RSS | Final compliance |
|---|---|---:|---:|---:|---:|---:|---:|
| CG (identity) | Failed at linear cap | Did not converge by 3,000; reported solver residual 2.9112e-5 | Not recomputed; solve threw before trace/summary output | Unavailable | 54.52 s | 358.3 MiB | Not produced |
| CGJacobi | Completed 2 updates | 2,569–2,631 (mean 2,608.7) | 9.9824e-9 | 0.000011 / 6.630 s | 67.97 s | 358.4 MiB | 12.7313086581 |
| CGSSOR (ω=1.2) | Completed 2 updates | 967–1,063 (mean 1,020) | 9.9897e-9 | 0.003718 / 17.617 s | 65.31 s | 358.1 MiB | 12.7313086576 |

Both successful probes reached the same volume (0.4) and essentially the same objective. Their timings include the full process and are single-run evidence; this fixed two-update probe does not establish a general speed ranking. SSOR reduced iteration count relative to Jacobi but took more cumulative preconditioner application time. Plain CG did not meet the declared cap and has no recomputed true residual because the solve threw before diagnostics were written. The failure is retained as a qualification result, not described as a residual pass.

## Artifacts and scope

The archived manifests record source commit `fd5461771151899b77dadb7c84e2239e4543dd15`, resolved settings, execution environment, logs, timing files, histories, and density fields where the run completed. Large-run artifacts live under [`docs/assets/data/preconditioner-512x256-matched/`](../docs/assets/data/preconditioner-512x256-matched/); fixed-density reference run records are under its `8x4-reference/` directory. The archived runner records predate the current scale-manifest schema, so they are kept as run records; the three 512×256 scale manifests validate against the current schema. All records point to local relative artifact paths.

This completes the current assembled preconditioner comparison. It does not qualify AMG, matrix-free preconditioners, GPU PDE solves, or convergence of the optimization designs. The next roadmap item is task 2.B.4: predict filter storage and index growth before allocation, then compare those predictions with measured neighbor counts.

## Coarse initial guess screen

An [independent sparse screen](cg_coarse_initial_guess.py) compares
unpreconditioned CG with zero and one-time coarse Q1 initial guesses.
The coarse guess uses a Galerkin solve at half resolution, prolongated
to the fine grid. The screen keeps the 3,000-iteration cap and 1e−8
tolerance. It uses exact clipped traction integration.

On uniform density 0.4, both guesses converge in 2,577 and 2,269
iterations respectively. On the archived two-update VTU density, both
reach the cap. The true residuals are 0.2553 and 2.29e−4 respectively.
The VTU reader reconstructs cell values from exported fields, and the
screen uses the current clipped-load rule. This is a diagnostic of the
current discretization, not a replay of the historical failed solve.
A one-time coarse guess does not qualify the plain-CG path.

[Uniform screen](../docs/assets/data/cg-coarse-uniform.json)
· [Archived-field screen](../docs/assets/data/cg-coarse-field.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/cg_coarse_initial_guess.py --output /tmp/cg-uniform.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/cg_coarse_initial_guess.py --density-vtu \
  docs/assets/data/preconditioner-512x256-matched/512x256-cgjacobi/elasticity-cantilever-512x256-assembled-cg-jacobi-probe.vtu \
  --output /tmp/cg-field.json
```

## Overlapping-patch initial guess

The [bounded patch screen](cg_coarse_initial_guess.py) adds one-time
overlapping local corrections and Galerkin coarse corrections before
unpreconditioned CG. Local factors are streamed one at a time to respect
the memory cap. The CG iteration itself still uses the identity
preconditioner. This is a warm-start experiment.

On the archived heterogeneous field, two sweeps with 64-cell blocks and
8-cell overlap reduced the final true residual from 2.285e−4 to 2.068e−5.
With 128-cell blocks and 16-cell overlap it reached 2.054e−5. Both exhausted
the 3,000 CG iterations and missed 1e−8. Peak process RSS was 579,848
and 704,984 KiB respectively. The added setup cost did not qualify the path.

The native solver now reports the recomputed true relative residual on
failure while continuing to reject incomplete solves. The current native
512×256 matrix-free probe stopped after 3,000 iterations with true residual
0.415964 against 5e−9. Its initial projected state differs from the
archived VTU screen, so these residuals are not directly comparable.

[Patch and failure evidence](../docs/assets/data/cg-patch-warm-start-20261225/)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
FIELD=docs/assets/data/preconditioner-512x256-matched/512x256-cgjacobi/elasticity-cantilever-512x256-assembled-cg-jacobi-probe.vtu
$PY benchmarks/cg_coarse_initial_guess.py --schwarz-sweeps 2 --density-vtu "$FIELD" --output /tmp/patch64.json
$PY benchmarks/cg_coarse_initial_guess.py --schwarz-sweeps 2 --patch-size 128 --density-vtu "$FIELD" --output /tmp/patch128.json
python3 tools/topd2.py run docs/assets/data/c3-plain-cg-2d-20-20261216/case.json --backend serial --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/native-cg --no-realization
```

## Extended fixed-field patch warm start

The same archived 512×256 field was screened with 128-cell patches and
16-cell overlap. Each sweep performs streamed local solves and a Galerkin
coarse correction before the unpreconditioned CG solve. The CG cap remains
3,000 and the relative tolerance remains 1e−8.

| Sweeps | CG iterations | True residual | Setup seconds |
| ---: | ---: | ---: | ---: |
| 4 | 3,000 | 1.85e−6 | 17.3 |
| 8 | 3,000 | 1.51e−8 | 33.6 |
| 12 | 16 | 9.27e−9 | 49.8 |
| 16 | 0 | 4.90e−9 | 66.1 |

The 12-sweep guess meets the fixed-field tolerance after CG. The 16-sweep
guess already meets it before CG. These setup costs include repeated local
factorizations. The native matrix-free path does not implement this guess,
and its scientific field and tolerance differ. The native gate remains open.

[4 sweeps](../docs/assets/data/cg-patch-warm-start-20261225/patch4.json)
· [8 sweeps](../docs/assets/data/cg-patch-warm-start-20261225/patch8.json)
· [12 sweeps](../docs/assets/data/cg-patch-warm-start-20261225/patch12.json)
· [16 sweeps](../docs/assets/data/cg-patch-warm-start-20261225/patch16.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
FIELD=docs/assets/data/preconditioner-512x256-matched/512x256-cgjacobi/elasticity-cantilever-512x256-assembled-cg-jacobi-probe.vtu
for n in 4 8 12 16; do
  build/reference-venv/bin/python benchmarks/cg_coarse_initial_guess.py \
    --density-vtu "$FIELD" --schwarz-sweeps "$n" --patch-size 128 \
    --output "/tmp/cg-patch$n.json"
done
```
