# Capturing and replaying a failed elasticity SAND QP

## Woodbury setup comparison

On the archived [32×16 QP30](../docs/assets/data/sand-elasticity-kkt-snapshot-replay/qp30/qp-30.json), median Schur setup fell from 0.908 to 0.461 seconds (49%), and median Woodbury method time from 0.952 to 0.505 seconds (47%). All six solves took two GMRES iterations, with relative residual 1.5807108255796673e−8, zero regularization and no low-rank fallback.

The baseline used ordered maps for both halves of every column outer product. The revised assembly walks sorted constraint rows, accumulates the upper triangle in reusable workspace, and mirrors each completed nonzero once. Each column cursor skips exactly the earlier rows containing that column. This preserves summation order for each entry and needs only linear scratch storage in addition to the sparse rows and column index.

Release build, GNU 15.2, one thread, 4 GiB address-space cap. Run the replay command below with the archived snapshot on the parent revision (`9a4844b`) and the revised code. Rows are in execution order; timings are seconds from `woodbury_exact`, excluding snapshot parsing and the two other methods. The replay JSON build field describes the snapshot producer.

| Assembly | Setup | Apply | Method total |
| --- | ---: | ---: | ---: |
| Map | 0.928155 | 0.039660 | 0.971684 |
| Row | 0.462792 | 0.039822 | 0.506290 |
| Row | 0.460933 | 0.039837 | 0.504764 |
| Map | 0.885510 | 0.041246 | 0.930449 |
| Map | 0.907511 | 0.039878 | 0.951568 |
| Row | 0.457691 | 0.038833 | 0.500391 |

This measures setup cost on a fixed system. It does not measure optimizer speedup or explain the late GMRES failure. The next useful sample is a QP with elevated iteration count and its original L-BFGS history.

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

A production QP snapshot is now available from a fresh, isolated 20-update-cap
32×16 uniform-start run. QP solve 30 (SQP iteration 17) contains 2,756 primal
variables and 2,244 constraint rows. The run reached its cap after 33 QPs; it
did not resume the stopped 2,400-update attempt. Its build metadata records
source revision `a459a0e7b6bf664967dcfec9ebf1c4363466fb19`, a clean tracked tree,
GNU 15.2.0, and Release configuration.

| Method | GMRES iterations | Retry result | True relative residual | Schur setup | Schur apply | Total replay |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Woodbury exact Schur | 2 | δ=0 converged | 1.581e−8 | 0.943 s | 0.038 s | 0.985 s |
| Explicit exact Schur | 2 | δ=0 converged | 1.581e−8 | 3.469 s | 0.142 s | 3.628 s |
| Diagonal Schur | 11,093 total | δ=0 hit 10,000 cap; δ=4.953e−9 converged in 1,093 | 9.970e−8 | 0 s | 0.012 s | 11.585 s |

Woodbury and explicit exact Schur give the same two-iteration solve; Woodbury
is about 3.7× faster on this QP. Diagonal Schur needs regularization and 11,093
iterations across retries. The captured QP therefore supports retaining the
current Woodbury method and rejects diagonal Schur for this system. It does not
locate or explain the late-state 2,400-update failure: this is an early-to-middle
QP from a new trajectory, not a snapshot of the failed QP. The snapshot, replay,
case, optimizer summary, and resource logs are archived in
[`docs/assets/data/sand-elasticity-kkt-snapshot-replay/qp30/`](../docs/assets/data/sand-elasticity-kkt-snapshot-replay/qp30/).
New captures record configure-time provenance, but not a cryptographic
executable fingerprint.

Reproduce the bounded run and replay with the commands in the
[QP30 archive README](../docs/assets/data/sand-elasticity-kkt-snapshot-replay/qp30/README.md).

## Stopped-run archive audit · 2026-12-14

The archived 32×16 filtered failure was checked for replay inputs. Its directory
contains only the case, resolved settings, resource log, terminal error, and
README; it has no per-QP KKT matrix data. The reported 10,000 GMRES iterations
and relative residual of 1.02e−4 are therefore not enough to compare Schur
choices on that failed system. The long failed solve was not restarted for this review, and no
preconditioner was changed. The archive commit (814bdb5) is a descendant of the low-rank exact-Schur
implementation commit (51e6905), and its source tree wires that Woodbury path.
The archive does not record a binary hash or build revision, so the exact
executable provenance cannot be proven. This is evidence that the failure was
intended to exercise the Woodbury path, not a controlled replay of a known QP.
A replay of the specific failed late-state QP remains open; QP 30 above is a separate bounded capture and cannot substitute for that missing system.

## First expensive QP threshold · 2026-12-14

The new selector captures the first completed QP whose total GMRES work
reaches the requested threshold, including retries. It saves the system
before the next active-set or L-BFGS update. Fixed-index and terminal-failure
capture remain available. The result records whether a match was found.

At a threshold of three, the 20-update uniform control had 33 QPs and the
reconstructed-endpoint new start had 72. Both peaked at two iterations,
with no retries or snapshots. Fixed-system replay is deferred until a
qualifying snapshot exists. Neither run identifies the failed late-state
system, and the long optimization remains stopped.

See the [bounded diagnostic archive](../docs/assets/data/sand-elasticity-kkt-threshold-20261214/README.md)
for inputs, traces, resource measurements and reproduction commands.
