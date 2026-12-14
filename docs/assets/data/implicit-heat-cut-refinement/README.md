# Fixed-density cut-heat mesh refinement

This reanalysis uses the archived final physical density from the nested
cut-heat pilot. It subdivides the original 33×29 sampled level-set grid to
65×57, 129×113, and 257×225 by evaluating the original bilinear interpolant at
nested nodes. The represented zero contour is therefore held fixed. Each
active child cell inherits its parent's physical density; the executable
checks that every active child has an active parent.

No optimizer or design update is run. This is a fixed-density analysis-mesh
refinement, not a reoptimized mesh-convergence study. The geometry remains the
pilot's bilinear sampled ellipse, while the separate conformal comparison uses
the analytic ellipse.

## Results

The 257×225 solve has 10,570 state DoFs, compliance 3.37573266, relative
algebraic residual 5.33e−15, and relative heat-balance error 4.35e−13. Its
compliance is 1.20% above the 129×113 result and 0.70% below the finest
128×1024 conformal result (3.39953222). The common-point state RMS shift from
129×113 to 257×225 is 0.01044. Represented area changes by less than 7e−8 over
the ladder, and the density volume fraction remains 0.4 to the displayed
precision.

The final solve took 0.59 s in the complete process and peaked at 100,624 KiB
RSS under a 4 GiB virtual-memory limit. `comparison.csv` contains the measured
ladder, `stdout.txt` retains the concise run output, and `resource.txt` records
the command and process resource usage.

## Reproduction

```sh
cmake --build build/repo-serial --target implicit_heat_cut_refinement --parallel 1
ulimit -v 4194304
/usr/bin/time -v build/repo-serial/implicit_heat_cut_refinement \
  docs/assets/data/implicit-heat-nand-pilot \
  docs/assets/data/implicit-heat-cut-refinement/comparison.csv
```

The implementation is [`implicit_heat_cut_refinement.cc`](../../../../benchmarks/implicit_heat_cut_refinement.cc).
