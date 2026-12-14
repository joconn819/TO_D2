# Capturing and replaying a failed elasticity SAND QP

## Purpose

The archived 32×16 filtered SAND failure contains no per-QP matrix data, so it cannot identify why the late QP reached 10,000 GMRES iterations. A fixed-system comparison needs the exact scaled active rows, right-hand side, Hessian action, regularization schedule, and solver options from one production QP.

An opt-in terminal-failure capture now writes those inputs only after every matrix-free KKT regularization retry fails. The snapshot stores the assembled KKT right-hand side, sparse active constraints in optimizer-scaled coordinates, the Hessian diagonal and matrix scale, the L-BFGS initial scale and ordered secant pairs, the complete retry schedule with effective regularizations, and the GMRES settings. Successful QPs do not materialize or write a snapshot.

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

The replay reports each method’s per-retry GMRES work, true residual, fallback count, Schur setup/application time, and elapsed time. It does not advance the optimization trajectory.

## Verification and limits

The serialized repository build succeeds. Two-variable synthetic KKT snapshots with zero and one L-BFGS secant pair exercised the reader and all three paths; each method converged in two GMRES iterations, with true relative residuals at or below 2.22e−16. This checks the replay plumbing only and provides no production preconditioner evidence.

No production snapshot has been captured and no optimizer was restarted. The current sparse-base plus bounded-rank Woodbury Schur remains the best measured SAND preconditioner. Capture an actual failing QP in a separately bounded run before considering another replacement.

## Stopped-run archive audit · 2026-12-14

The archived 32×16 filtered failure was checked for replay inputs. Its directory
contains only the case, resolved settings, resource log, terminal error, and
README; it has no per-QP KKT matrix data. The reported 10,000 GMRES iterations
and relative residual of 1.02e−4 are therefore not enough to compare Schur
choices on that failed system. No solve was restarted for this review, and no
preconditioner was changed. A production replay remains open until a real QP
snapshot exists.
