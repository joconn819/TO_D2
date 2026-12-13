# 16×8 two-load exact Schur L-BFGS diagnostic

This 15-update uniform-start diagnostic uses 12-pair L-BFGS, restarted GMRES, and the sparse UMFPACK factorization of the Schur matrix assembled with the current inverse-Hessian action. It stops at the update cap, with compliance 13.7747604 and projected stationarity 959.41. PDE residual is 1.43e−14 and independent NAND compliance gap is below 1.1e−13. The maximum reported true KKT residual is 9.94e−8; 594 GMRES iterations were accumulated across 15 QP solves, with no recovered linear failures. Wall time was 4.96 s and peak RSS 119,764 KiB.

The exact Schur factor lowers GMRES work substantially relative to the diagonal Schur diagnostic, but this L-BFGS run does not approach stationarity. The maximum Hessian entry bound exceeded the 1e6 reset threshold and one restart was recorded. This is not a convergence result or a replacement for the verified full-BFGS sparse UMFPACK path.
