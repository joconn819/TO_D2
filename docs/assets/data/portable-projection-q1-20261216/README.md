# Portable projection evidence

Beta 4 and 8 runs use radius 0.2, threshold 0.5, Jacobi and five updates.
Each directory contains four execution records, logs, fields and parity audit.
The runner recorded the working revision and dirty flag at launch. The source
used for these builds is committed as `1b6a2870ddd1f584f37e120eb1c77b2b395b9ab1`;
the working tree also contained the in-progress plan update. The scale runs
used the earlier binaries and are reported separately.

The logged derivative check includes centered differences of both compliance
and physical volume with respect to two raw design coordinates.
