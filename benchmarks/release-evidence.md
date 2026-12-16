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
resource trace per run.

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
