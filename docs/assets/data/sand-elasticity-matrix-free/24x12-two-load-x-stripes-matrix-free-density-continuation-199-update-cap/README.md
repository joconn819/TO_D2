# 24×12 two-load density-only continuation · 199 updates

This 200-iteration-budget run starts from the final density of the 399-update original-start run and reinitializes the limited-memory SQP model. It lowers weighted compliance from 3.56394 to 3.46148, keeps volume at 0.4, and stops at projected stationarity 1.156. Per-load PDE residuals remain below 7.2e−15; independent NAND compliance gaps are below 9.1e−14 relative.

It performs 772 QP solves and 1,715 GMRES iterations, takes 13:47.45, and peaks at 398,012 KiB RSS. The density-only restart improves objective but loses the previous run's curvature history and does not pass stationarity; it is not a converged mesh result.

Reproduce from the repository root with `python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-density-continuation-199-update-cap/case.json --executable build/repo-serial/topd2 --output-dir /tmp/topd2-sand-24x12-cont --no-realization --gnu-time /usr/bin/time --gnu-time-log /tmp/topd2-sand-24x12-cont/resource.txt`.
