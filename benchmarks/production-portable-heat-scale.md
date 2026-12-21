# Production portable heat scale

The production Q1 heat operator completed paired 20-update Serial and CUDA
runs at 512×256 and 40³. Both one-update pilots passed at each size. The
20-update runs ended at the iteration limit with volume fraction 0.4.

| Grid | Backend | Wall seconds | Peak host MiB | Sampled device MiB |
| --- | --- | ---: | ---: | ---: |
| 512×256 | Serial | 1058.78 | 466.4 | — |
| 512×256 | CUDA | 693.60 | 531.1 | 334.0 |
| 40³ | Serial | 91.11 | 1154.6 | — |
| 40³ | CUDA | 32.03 | 1357.5 | 726.0 |

Maximum objective relative gaps were 3.67e−11 and 9.96e−12 for 2D and 3D.
Maximum raw design gaps were 1.05e−9 and 6.21e−12. The largest true residual
was 1.00e−8 rounded, within each case's declared tolerance.

The runs used one host thread on an RTX 4060 Laptop GPU, with 4 GiB host RSS,
6 GiB sampled device, 600 s pilot and 3600 s full-run limits. Other work
overlapped portions of the runs, so the timings do not establish isolated
speedup. Device sampling can miss short peaks. These are fixed-budget
default-stack results and do not qualify the full option matrix.

The [archive](../docs/assets/data/production-portable-heat-scale-20261220/)
contains cases, execution records, logs, histories, solver traces and
compressed raw designs for the full runs. Executable and source SHA-256
values are recorded in each execution record.

## Reproduce

Use a fresh output directory and a passing pilot for each backend and grid.

```sh
python3 tools/run_portable_case_scale.py --dimension 3 --backend serial \
  --updates 1 --executable build/repo-serial/projection-bin/topd2 --output build/heat3-pilot
python3 tools/run_portable_case_scale.py --dimension 3 --backend serial \
  --updates 20 --executable build/repo-serial/projection-bin/topd2 \
  --pilot build/heat3-pilot/execution.json --output build/heat3-serial
```

Repeat with `--backend cuda` and the CUDA executable, then run
`tools/compare_portable_case_scale.py` on the two full-run directories.
