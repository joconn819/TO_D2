# Native CGMG alternative on the large 2D elasticity case

The [matched case](../cases/c3-cgmg-alternative-2d-20.json) retains the
512×256 robust RAMP configuration and 20-update budget of the stopped
plain-CG probe. It selects the existing native matrix-free geometric
multigrid preconditioner. The run completes all 20 updates with 23 state
solves, at most 32 linear iterations and maximum true residual 4.92e−9.
Volume error is below 8.87e−13. Compliance falls from 31.01397 to
3.02020. Peak process RSS is approximately 274 MiB.

This qualifies the tested CGMG alternative at the fixed budget. The
optimization stops with design change 0.1. Plain CG and optimization
convergence remain unqualified. The different preconditioner changes the
solver path.

[Run evidence](../docs/assets/data/c3-cgmg-alternative-20261225/)
· [Audit](../docs/assets/data/c3-cgmg-alternative-20261225/audit.json)

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 HWLOC_COMPONENTS=-gl
timeout 3600 python3 tools/topd2.py run cases/c3-cgmg-alternative-2d-20.json \
  --backend serial --executable build/repo-serial/projection-bin/topd2 \
  --output-dir /tmp/cgmg-alternative --no-realization
python3 benchmarks/check_c3_cgmg_alternative.py /tmp/cgmg-alternative --output /tmp/audit.json
```
