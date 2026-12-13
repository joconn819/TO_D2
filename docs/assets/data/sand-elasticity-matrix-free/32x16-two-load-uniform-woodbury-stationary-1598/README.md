# 32×16 two-load uniform matrix-free SAND · Woodbury stationary run

This 512-cell refined tier stops feasible and stationary after 1,598 updates from the uniform 0.4 density field. Weighted compliance is 3.509122, volume is 0.4, and projected stationarity is 7.972e-07. Per-load PDE residuals are 1.316e-14 and 1.171e-14; independent NAND relative compliance gaps are 1.424e-13 and 1.320e-13.

There are 2,756 packed variables, 2,244 equality rows, a 5,000-dimensional base optimizer system, and maximum active KKT dimension 5,483. The run performs 5,280 QP solves and 10,581 GMRES iterations; maximum true KKT relative residual is 8.689e-08. Wall time is 13:05.82 and peak RSS is 1,057,412 KiB under the 4 GiB cap.

The matched x-striped 32×16 start also stops stationary, at compliance 3.795789 after 1,495 updates. The uniform start reaches a different stationary design at compliance 3.509122. Both use identity density mapping and zero filter radius, so this is initialization sensitivity evidence at one resolution, not mesh convergence or a fixed-length-scale topology result.
