# 24×12 two-load x-striped matrix-free SAND attempt (incomplete)

The bounded-memory elasticity SAND envelope was extended to admit a 24×12 Q1 two-load system: 288 design cells, 650 state DoFs per load, 1,588 packed variables, and a 2,888-dimensional base optimizer system. The x-striped initial field has mean density 0.4 and range 0.3–0.5.

The run used 12-pair dynamically scaled L-BFGS, matrix-free restarted GMRES, and the sparse inverse-Hessian Schur factor, with one CPU thread and a 4 GiB address-space limit. It was interrupted after 20:09.97 wall time before any final optimization summary or density was written. `/usr/bin/time` measured 395,512 KiB peak RSS. The run therefore establishes a bounded runtime/resource observation only; it does not establish feasibility, stationarity, or mesh convergence.

The reproducible `case.json`, resolved input, structured initial density, and resource trace are archived here. To resume this qualification, raise the iteration/runtime budget or improve solve cost, then require the final stationarity gate and independent per-load NAND reanalysis before calling it a mesh pass.
