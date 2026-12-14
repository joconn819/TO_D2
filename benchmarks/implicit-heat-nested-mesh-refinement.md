# Reoptimized nested cut-heat mesh refinement

## Scope

This comparison extends the fixed-density cut refinement study with nested
NAND/MMA optimization on two refined analysis/design grids. Each grid samples
the archived 33×29 bilinear level-set interpolant at nested nodes, preserving
the represented zero contour. Both refined optimizations use a uniform 0.40
start, a physical density-filter radius of 0.16, SIMP `p=3`, minimum density
0.05, volume limit 0.40, move limit 0.15, and a five-update stability window
at maximum design change `1e−3`. Optimizer state is not transferred between
meshes; the runs are independent uniform-start optimizations.

## Results

| Grid nodes | Active cells | State DoFs | Updates | Stop | Initial compliance | Final compliance | Volume | Residual / heat balance |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 33×29 | 190 | 223 | 64 | Design change | 6.13569567 | 2.78476948 | 0.400000 | 5.53e−14 / 5.83e−14 |
| 65×57 | 686 | 747 | 255 | Design change | 6.32119441 | 2.98967593 | 0.400000 | 2.36e−14 / 4.20e−14 |
| 129×113 | 2,641 | 2,761 | 520 | Design change | 6.35722821 | 3.04844136 | 0.400000 | 1.12e−14 / 1.92e−13 |
| 257×225 | 10,333 | 10,570 | 493 | Design change | 6.36456992 | 3.10164601 | 0.400000 | 4.88e−15 / 4.28e−13 |

At each refined mesh, the reoptimized result can be compared with the same
mesh reanalysis of the original coarse physical density prolonged piecewise
constantly to child cells. The fixed-field compliances are 3.18595029 on
65×57 and 3.33574282 on 129×113. Reoptimization lowers those responses by
6.16% and 8.61%, respectively, with the same volume target. The reoptimized
compliance rises 1.97% from 65×57 to 129×113. The preserved bilinear domain
area varies by less than 7e−8 over the fixed-density cut refinement ladder.
The 257×225 run took 108.44 s and peaked at 283,876 KiB RSS under the same
4 GiB virtual-memory limit. Compliance rises 1.75% from 129×113 to 257×225.

These results establish that the case-file nested optimizer and its active-cell
guard work through 10,333 design cells. They do not establish a common optimum,
topology convergence, or filter-state transfer: each mesh starts uniformly,
and these refined levels are independent starts. The runs do not show
monotonic convergence to a common optimum. The 129×113 run took 30.47 s and
peaked at 92,796 KiB RSS under a 4 GiB virtual-memory limit. The 65×57 run
took 5.32 s and peaked at 71,944 KiB. Full histories, density fields, resolved
cases, and resource records are archived in
[`docs/assets/data/implicit-heat-nand-refinement/`](../docs/assets/data/implicit-heat-nand-refinement/).

## Reproduction

Generate the nested level-set samples from the base case's bilinear interpolant:

```sh
python3 benchmarks/refine_sampled_level_set.py \
  cases/implicit-ellipse-heat-nested-nand.json \
  cases/implicit-ellipse-heat-levelset.csv \
  cases/implicit-ellipse-heat-levelset-65x57.csv --factor 2
python3 benchmarks/refine_sampled_level_set.py \
  cases/implicit-ellipse-heat-nested-nand.json \
  cases/implicit-ellipse-heat-levelset.csv \
  cases/implicit-ellipse-heat-levelset-129x113.csv --factor 4
python3 benchmarks/refine_sampled_level_set.py \
  cases/implicit-ellipse-heat-nested-nand.json \
  cases/implicit-ellipse-heat-levelset.csv \
  cases/implicit-ellipse-heat-levelset-257x225.csv --factor 8
```

Then build serially and run each case under the stated memory cap:

```sh
cmake --build build/repo-serial --target topd2 --parallel 1
ulimit -v 4194304
python3 tools/topd2.py run cases/implicit-ellipse-heat-nested-nand-65x57.json \
  --executable build/repo-serial/topd2
python3 tools/topd2.py run cases/implicit-ellipse-heat-nested-nand-129x113.json \
  --executable build/repo-serial/topd2
python3 tools/topd2.py run cases/implicit-ellipse-heat-nested-nand-257x225.json \
  --executable build/repo-serial/topd2
```

The original attempted SAND solve was not restarted; these are separate nested
NAND heat optimizations.
