# Large-grid realization without density VTU

Four 20-update cases used the in-memory physical density path with realization
enabled and density output disabled. The runs used one thread and a 4 GiB
per-process address-space cap. All produced validated watertight solids and
successful solid reanalyses. No density VTU was written.

| Grid | Runner wall s | App peak RSS MiB | Solid free residual | Balance error |
| --- | ---: | ---: | ---: | ---: |
| Elasticity 512×256 | 764.7 | 210.6 | 2.66e−10 | 3.48e−11 |
| Elasticity 64×32×32 | 777.1 | 401.4 | 5.32e−11 | 2.40e−11 |
| Heat 512×256 | 153.3 | 147.6 | 7.83e−12 | 8.24e−12 |
| Heat 40³ | 455.7 | 122.6 | 1.62e−11 | 7.28e−13 |

Runner wall time includes Python geometry processing and solid reanalysis.
The RSS column is the optimization application process measured by GNU time;
it excludes the Python realization process. The optimization residuals were
below 1e−8 and the target volume was 0.4. The runs stopped at their
20-update budgets.

The [archive](../docs/assets/data/c3-output-memory-20261215/summary.json)
contains the manifests, histories, realization records and solid responses.
Large STL and profile files are gzip-compressed. The summary gives SHA-256
hashes of their uncompressed contents. The [cases](../cases/c3-output-memory/)
can be rerun sequentially with

```sh
python3 tools/c3_run_outputs.py cases/c3-output-memory FRESH \
  --executable build/repo-serial/topd2
python3 tools/c3_archive_outputs.py FRESH ARCHIVE
```

Each run has a 3,600 s limit. The archive tool checks geometry orientation,
watertightness, residuals and balance before copying evidence.
