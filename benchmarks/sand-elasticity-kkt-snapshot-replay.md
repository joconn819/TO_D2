# Capturing and replaying a failed elasticity SAND QP

## Purpose

The archived 32×16 filtered SAND failure contains no per-QP matrix data, so it cannot identify why the late QP reached 10,000 GMRES iterations. A fixed-system comparison needs the exact scaled active rows, right-hand side, Hessian action, regularization schedule, and solver options from one production QP.

The failure-only capture writes those inputs after every matrix-free KKT regularization retry fails. A separate opt-in selector now captures one chosen QP before its solve, so a slow or difficult QP can be replayed without waiting for terminal failure. `--kkt-snapshot-qp` is a one-based QP solve index; `--kkt-snapshot` supplies its output path. The snapshot records its QP index and capture reason. Both paths store the assembled KKT right-hand side, sparse active constraints in optimizer-scaled coordinates, the Hessian diagonal and matrix scale, the L-BFGS initial scale and ordered secant pairs, the complete retry schedule with effective regularizations, and the GMRES settings. The selected capture does not alter the KKT solve.

## Capture and replay

Use a bounded elasticity SAND_SQP case and select an unused snapshot path:

```sh
python3 tools/topd2.py run CASE.json \
  --executable build/repo-serial/topd2 \
  --kkt-failure-snapshot build/failed-qp.json
```

If a QP exhausts all retries, the optimizer reports the snapshot path. Replay the same linear system against the current bounded-rank Woodbury Schur, the explicit exact Schur factor, and diagonal Schur:

```sh
build/repo-serial/kkt_snapshot_replay build/failed-qp.json
```

For a future bounded trajectory, choose a QP solve index and a fresh output path:

```sh
python3 tools/topd2.py run CASE.json \
  --executable build/repo-serial/topd2 \
  --kkt-snapshot-qp 500 \
  --kkt-snapshot build/qp-500.json
build/repo-serial/kkt_snapshot_replay build/qp-500.json
```

The optimization result records the requested QP index and the captured path (empty if the run stopped before reaching that index). New snapshots also record the configured source revision, tracked-tree dirty flag, compiler ID/version, and build type; replay output carries those fields through. Older snapshots remain readable and report unknown build identity. This is configure-time provenance, not a binary hash. The replay reports each method’s per-retry GMRES work, true residual, fallback count, Schur setup/application time, and elapsed time. It does not advance the optimization trajectory.

## Verification and limits

The serialized app and replay-tool builds succeed. Two-variable synthetic KKT snapshots with zero and one L-BFGS secant pair exercised the reader and all three paths; each method converged in two GMRES iterations, with true relative residuals at or below 2.22e−16. A separate 1×1 schema-v2 replay round-tripped the build metadata and all three methods converged in two iterations. These checks validate replay plumbing and metadata only; they provide no production preconditioner evidence.

No production snapshot has been captured and no optimizer was restarted. New captures will retain configure-time build provenance, but not a cryptographic executable fingerprint. The current sparse-base plus bounded-rank Woodbury Schur remains the best measured SAND preconditioner. A selected-QP capture is now available for a future bounded diagnostic; it still requires such a run before alternatives can be judged.

## Stopped-run archive audit · 2026-12-14

The archived 32×16 filtered failure was checked for replay inputs. Its directory
contains only the case, resolved settings, resource log, terminal error, and
README; it has no per-QP KKT matrix data. The reported 10,000 GMRES iterations
and relative residual of 1.02e−4 are therefore not enough to compare Schur
choices on that failed system. No solve was restarted for this review, and no
preconditioner was changed. The archive commit (814bdb5) is a descendant of the low-rank exact-Schur
implementation commit (51e6905), and its source tree wires that Woodbury path.
The archive does not record a binary hash or build revision, so the exact
executable provenance cannot be proven. This is evidence that the failure was
intended to exercise the Woodbury path, not a controlled replay of a known QP.
A production replay remains open until a real QP snapshot exists.
