# 16×8 uniform filtered SAND · 24-pair L-BFGS diagnostic

This experiment kept the 0.25 physical filter radius and smaller packed step radius, increasing L-BFGS memory from 12 to 24 pairs. It ended with `line_search_failed` after 2,893 updates at compliance 8.508231 and projected stationarity 9.078e-04. PDE residuals are ≤3.286e-15 and independent NAND gaps ≤2.546e-14. Maximum relative KKT residual is 8.891e-08; non-descent Hessian resets: 1,052.

Wall time is 11:10.58; peak RSS is 127,940 KiB. Relative to the 12-pair run from the same uniform start, this setting produced effectively identical compliance and stationarity, with more resets and longer runtime. It does not pass stationarity and is retained as a tuning diagnostic only.
