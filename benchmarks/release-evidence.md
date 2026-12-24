# Release evidence inventory

The [inventory](release-evidence.json) links selected run IDs to case inputs,
reports, artifact directories, reproduction commands and limits. The
[manifest](release-evidence-manifest.json) records byte counts and SHA-256
hashes. Verify it with `python3 tools/audit_release_evidence.py`. Refresh with
`--write` only after reviewing changed evidence.

Historical runs did not consistently record exact source revisions or
dependency identities. The inventory records that limitation and the observed
native executable hash. The clean checkout reproduction runner records its
source revision, executable hash, exact command, exit status, time limit and
resource trace per run. New executions also record the CMake cache hash,
compiler version, selected configuration paths, Python package versions and
SHA-256 hashes of libraries resolved by `ldd`. Dynamically loaded libraries
and source revisions of prebuilt dependencies require separate provenance.
The identity collector is checked by
`python3 tests/test_release_build_identity.py`.

## Clean checkout procedure

Configure against installed deal.II and Kokkos, then build serially under
the 4 GiB cap. Build `topd2` and `implicit_heat_nested_nand` in the same
build tree. Run from a clean checkout:

```sh
ulimit -v 4194304
cmake -S . -B BUILD -DCMAKE_BUILD_TYPE=Release \
  -DDEAL_II_DIR=DEAL_II -DKokkos_DIR=KOKKOS
cmake --build BUILD --target topd2 --parallel 1
cmake --build BUILD --target implicit_heat_nested_nand --parallel 1
python3 tools/reproduce_release_slice.py --source . --executable BUILD/topd2 \
  --implicit-executable BUILD/implicit_heat_nested_nand --output OUT --large
```

The runner uses one thread and a 3,600 s limit per run. It records failures
and timeouts and continues independent runs. The large cases use the existing
3D default and high-cost settings. The figure is regenerated from archived
manifests and checked against the committed SVG. These checks cover a
selected slice; the complete release gate remains open while the other
benchmark and method qualification tasks remain open.

## Clean checkout run, December 16

The [complete archive](../docs/assets/data/clean-release-20261216/) contains
execution records, raw histories, solver traces, outputs, the figure,
resource records, build provenance and [numerical audit](../docs/assets/data/clean-release-20261216/audit.json).
Source revision: `afe3dadb233097202366ba488d4909d6dc4649bb`.
The detached checkout was built in Release with one compile job and a
4 GiB address-space cap, using deal.II 9.9.0-pre and Kokkos 5.3.1 Serial.
All eight commands returned zero and the generated figure matched the
archive. Commands and binary hashes are in each execution record.

| Run | Result | Maximum relative residual |
| --- | --- | --- |
| MVP | 124 states; change stop; compliance 21.677 → 3.5261; solid 2.7291 | 1.00e−8 |
| Heat NAND | 110 states; change stop; 7.2870 → 1.6798 | 9.99e−9 |
| Elasticity NAND | 58 states; change stop; 0.95019 → 0.23856 | 9.79e−10 |
| Heat SAND | 2 recorded rows; iteration limit; stationarity 0.106 | 7.99e−15 |
| Implicit heat | 64 rows; 6.1357 → 2.7848 | 9.78e−14 |
| Large default | 267 updates; change stop; 1.00297 → 0.143743 | 5.00e−9 |
| Large high cost | 225 updates; iteration limit; 1.50371 → 0.262805 | 4.99e−9 |

The large default and high-cost commands took 1,474 s and 2,749 s
respectively, within their 3,600 s caps. All recorded volumes were at most
0.400000000001. These are whole-command times on a shared workstation;
concurrent compilation and other activity can affect timing. The SAND result
is feasible evidence and fails the stationarity gate. The high-cost design
has no change-tolerance certificate. This selected slice does not close the
full release gate.

Verify the archive with:

```sh
python3 tools/audit_release_slice.py docs/assets/data/clean-release-20261216 --large
python3 tools/audit_release_evidence.py
```

## Clean checkout run, December 24

The [new archive](../docs/assets/data/clean-release-20261224/) contains the
[physical audit](../docs/assets/data/clean-release-20261224/audit.json),
execution identities, raw outputs and resource traces. Source revision
`74dcb26a1a2b9754276d5bab2bf3d2bd92b6a632` was cloned cleanly and built
in Release with one job and a 4 GiB address-space limit. The dependency
installations were reused from the workstation. Their runtime hashes and
configuration are recorded per execution. The Kokkos installation source
revision was not independently verified.

All eight commands returned zero and passed the numerical gates. The
figure matched the committed SVG. The MVP solid passed geometry and
equilibrium checks. The default 3D run stopped at 267 updates in 1,464 s
with 190,432 KiB peak RSS. The high-cost run reached its 225-update limit
in 2,770 s with 254,416 KiB peak RSS. Both stayed within the 3,600 s cap.
The SAND heat run had projected stationarity 0.106 and did not meet its
KKT gate. These results qualify the selected slice only.

```sh
python3 tools/audit_release_slice.py docs/assets/data/clean-release-20261224 --large
python3 tools/audit_release_evidence.py
```

The [research report](research-report.md) links selected results to run IDs.
Verify those links with `python3 tools/audit_report_trace.py`.

## Clean checkout repeat at 41caf402

The [repeat archive](../docs/assets/data/clean-release-41caf402/) records
the clean checkout at `41caf402623a9e39f59c1e9f8114a7ab692aeb78`.
The [numerical audit](../docs/assets/data/clean-release-41caf402/audit.json)
passes all eight commands. The default 3D run stops after 267 updates in
1,508.88 s with 186,804 KiB peak RSS. The high-cost run stops at its
225-update limit in 2,780.56 s with 256,936 KiB peak RSS. Both meet the
true-residual gate. The heat SAND run remains below the required stationarity
standard, with projected stationarity 0.106. This repeat predates the
weight-free named-load input change and does not qualify that change.

```sh
python3 tools/audit_release_slice.py docs/assets/data/clean-release-41caf402 --large
python3 tools/audit_release_evidence.py
```
