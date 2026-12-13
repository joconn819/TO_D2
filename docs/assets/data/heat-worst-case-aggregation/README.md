# Worst-case heat load aggregation and case-specific sinks

The 2D and 3D integrations minimize the maximum thermal compliance across two named additive heat-source cases. Each case may override the shared top-level cold sink with an `x_min` patch; cases without an override inherit the shared sink. The selected maximum response and its matching sensitivity drive each update; exact ties select the first case in declaration order. Case weights remain positive and normalized for input compatibility but are ignored in worst-case mode.

Serial and CUDA design-kernel runs were checked against the reported maximum response, finite-difference gradients, case-specific sink effects, and backend parity. These fixed-budget cases are integration checks, not converged designs or academic benchmark reproductions.

See `manifest.json` for parity deltas and test coverage, plus each dimension’s case JSON, resolved settings, optimization summaries, histories, and density VTUs.

## Reproducibility replay

The 2D Serial case was rerun on Dec 12, 2026 with the checked-in executable and a 1 GiB virtual-memory limit. The five-update run used 64,132 KiB peak process RSS and 0.25 s wall time. Initial and final thermal-compliance values match the archived CPU run within 7.1e−15; the final worst-case response is set by `lower-heater`. This is a reproducibility check of the existing fixed-budget case, not a convergence result.

The complete replay input, resolved settings, response history, solver trace, density field, timing output, GNU `time -v` log, executable and case hashes, and memory record are in [`2d/serial-reproduction/`](2d/serial-reproduction/). From the repository root, reproduce it with:

```sh
ulimit -v 1048576
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tools/topd2.py run cases/heat-worst-case-sources-2d.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/tod2-worst-case-demo \
  --gnu-time /usr/bin/time \
  --gnu-time-log /tmp/tod2-worst-case-demo.gnu-time.txt
```
