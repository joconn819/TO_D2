# 16×8 two-load L-BFGS / matrix-free KKT diagnostic

This 15-update uniform-start diagnostic uses the current experimental 12-pair L-BFGS Hessian action, restarted GMRES, and sparse UMFPACK Schur preconditioner. It is **not a convergence result**: the optimizer stops at its update limit with compliance 14.3333945 and projected stationarity 665.25. It does preserve both PDE equations (maximum residual 1.27e−14), and the independent NAND compliance gap is 2.70e−14. The largest reported true KKT residual is 9.95e−8; 14,073 GMRES iterations were accumulated across 15 QP solves. Peak RSS was 70,556 KiB and wall time 5.71 s.

The accepted moves remain trust-region limited while the untruncated QP step norms grow, so this run does not validate optimizer stationarity or the L-BFGS model. Full BFGS with sparse UMFPACK remains the verified production route.

Reproduce from the repository root with:

```sh
python3 tools/topd2.py run case.json --executable build/repo-serial/topd2 \
  --output-dir /tmp/topd2-matrix-free-lbfgs-inverse-15 \
  --no-realization --gnu-time /usr/bin/time \
  --gnu-time-log /tmp/topd2-matrix-free-lbfgs-inverse-15.time
```

The source case is based on the archived 16×8 two-load sparse-restoration case with the iteration budget set to 15.

A separate 100-update-budget trial failed before completion when one KKT GMRES solve reached its 10,000-iteration limit at relative residual 8.84e−3; it used 3:26 wall time and 70,664 KiB peak RSS. Its case, resolved inputs, failure message, and resource record are archived in the adjacent `16x8-two-load-lbfgs-inverse-100-gmres-cap-failure` directory.
