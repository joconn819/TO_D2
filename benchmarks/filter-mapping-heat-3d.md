# Large-grid heat filter-mapping screen

## Scope

This matched CPU screen compares the one-field sensitivity mapping with the two-field density mapping on the same generated 40×40×40 volume-to-sink heat problem. Both use MMA, NAND, SIMP with p=3, matrix-free CG, the same filter radius (0.15 m), target volume (0.4), move limit, four-update budget, and on-the-fly filter traversal. Projection and regularization are disabled in both. The mapping is the only modeled setting that changes.

Each run used one process at a time and a 4 GiB virtual-memory cap. The measured optimization problem has 64,000 cells and 68,921 optimization DoFs. The test is a large-grid option-compatibility screen, not a convergence or topology-quality qualification.

## Results

| Mapping | Initial → final thermal compliance | Final volume | Final gray fraction | Maximum true residual | Peak RSS | Wall time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Two-field density | 5.13245734 → 3.00968661 | 0.400000 | 0.950 | 9.89e−9 | 194,818,048 B | 121.95 s |
| One-field sensitivity | 5.13245734 → 3.02017125 | 0.400000 | 0.975 | 9.88e−9 | 194,793,472 B | 115.38 s |

Both runs completed all four updates and stayed within the 4 GiB cap. The maximum objective-history difference between the mappings was 0.01887; final compliance differs by 0.35% relative. The two-field result has a 2.5 percentage point lower gray fraction. Each run's largest Krylov count was 606 (two-field) or 551 (one-field). The objective and grayness differences are small at this budget; they do not establish that either mapping is preferable after convergence or realization.

## Verification and reproduction

The runner archived each original and resolved case, optimization history and summary, linear-solve trace, application timing, full VTU density output, GNU time report, and scale manifest under [`docs/assets/data/c3-filter-mapping-heat-3d/`](../docs/assets/data/c3-filter-mapping-heat-3d/). Manifests identify the build and source state. The actual runs used `/usr/bin/time -v` and a shell `ulimit -v 4194304`, ran sequentially, and exited successfully.

Reproduce either configuration with `python3 tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --run-id RUN_ID --tier large_cpu --output-dir OUTPUT --output-cadence normal --manifest-output MANIFEST`, while setting the 4 GiB cap in the launching shell. The checked-in case inputs are [`two-field density`](../cases/c3-filter-two-field-density-heat-3d.json) and [`one-field sensitivity`](../cases/c3-filter-one-field-sensitivity-heat-3d.json).
