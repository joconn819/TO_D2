# OC move-limit screen

The 128×64 fixed-radius cantilever screen compares four OC move limits.
All runs use the same immutable executable and a 350-update cap. The
0.1, 0.05, and 0.03 limits reach the 0.01 maximum-change tolerance at
updates 216, 312, and 260. The 0.02 limit reaches the cap with a change of
0.02. All final volume fractions are 0.4 to numerical precision.

The physical filter radius spans fewer cells on this mesh than on the
512×256 qualification grid. These results do not establish large-grid
convergence. Wall times include concurrent tests and are not performance
comparisons.

The [measurements](../docs/assets/data/oc-move-screen-20261215.json) include
the executable hash. Reproduce the cases with

```sh
ulimit -v 4194304
python3 tools/c3_oc_move_screen.py --executable build/repo-serial/verified-bin/topd2 --output /tmp/oc-move-screen
```
