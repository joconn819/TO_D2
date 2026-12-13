# 16×8 two-load uniform SAND · fixed physical filter stationary run

This uniform-start case uses a row-normalized density filter with physical radius 0.1875 on the 2×1 domain (1.5 cell spacings at this mesh). It stops feasible and stationary after 673 updates at compliance 7.140652, volume 0.400, and projected stationarity 8.535e-07. The active-set bound-multiplier release fix reduces the prior 2.934e−3 normalized dual violation to zero; the normalized Lagrangian-gradient residual is 8.535e-07. There are 92 active bounds at termination.

Per-load PDE residuals are ≤6.162e-15; independent NAND compliance gaps are ≤6.120e-14. Maximum relative KKT residual is 9.325e-08. Wall time is 1:28.17; peak RSS is 83,720 KiB under the 4 GiB cap. This establishes a stationary coarse rung; the matching 32×16 case at the same physical radius is running for a first fixed-length-scale mesh comparison.
