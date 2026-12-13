# 32×16 two-load x-striped matrix-free SAND · Woodbury stationary run

This 512-cell refined tier stops feasible and stationary after 1,495 updates with the exact low-rank Woodbury Schur path. Weighted compliance is 3.795789, volume is 0.4, and projected stationarity is 4.400e−7. Per-load PDE residuals are 1.851e−14 and 1.261e−14; independent NAND relative compliance gaps are 1.764e−13 and 1.391e−13.

There are 1,122 Q1 state DoFs per load, 2,756 packed variables, a 5,000-dimension base optimizer system, and maximum active KKT dimension 5,479. The run performs 4,897 QP solves and 9,803 GMRES iterations; the maximum true KKT residual is 7.565e−8. Wall time is 12:13.24 and peak RSS is 1,008,156 KiB under the 4 GiB cap.

The corresponding 16×8 x-striped Woodbury run stops at compliance 3.417823; this 32×16 run is about 11.1% higher. Both are stationary, and 16×8 nests in 32×16, but the optimization uses identity density mapping with zero filter radius. The comparison is a fixed-start resolution screen, not mesh convergence or a fixed-length-scale topology result. See the run record for the case and initial field.

Reproduce from the repository root with `python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-x-stripes-woodbury-stationary-1495/case.json --executable build/repo-serial/topd2 --output-dir /tmp/topd2-sand-32x16-woodbury-xstripes --no-realization --gnu-time /usr/bin/time --gnu-time-log /tmp/topd2-sand-32x16-woodbury-xstripes/resource.txt`.
