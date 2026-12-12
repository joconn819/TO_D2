# Large-grid heat filter-mapping screen

## Scope

This matched CPU screen compares the one-field sensitivity mapping with the two-field density mapping on the same generated 40×40×40 volume-to-sink heat problem. Both use MMA, NAND, SIMP with p=3, matrix-free CG, the same filter radius (0.15 m), target volume (0.4), move limit, 20-update budget, and on-the-fly filter traversal. Projection and regularization are disabled in both. The mapping is the only modeled setting that changes.

Each run used one process at a time and a 4 GiB virtual-memory cap. The measured optimization problem has 64,000 cells and 68,921 optimization DoFs. The test is a large-grid option-compatibility screen, not a convergence or topology-quality qualification.

## Four-update screen

The initial four-update integration screen ended at compliance 3.00969 / gray fraction 0.950 for two-field density and 3.02017 / 0.975 for one-field sensitivity. Both stayed at volume 0.4, with maximum residual below 9.9e−9 and about 195 MB peak RSS. Complete inputs and outputs for those preliminary runs are in [`docs/assets/data/c3-filter-mapping-heat-3d/`](../docs/assets/data/c3-filter-mapping-heat-3d/). The longer matched runs below supersede this as the main comparison.

## Twenty-update comparison

Both cases were rerun from their initial uniform design with a 20-update budget. The two-field run completed in one process. The one-field attempt was interrupted when the roadmap work was paused, then rerun from its initial design; no checkpoint or continuation state was used. The completed manifest keeps a `-resumed` run-ID suffix to distinguish that attempt. Both completed runs used separate processes under 4 GiB caps.

| Mapping | Initial → final thermal compliance | Final volume | Final gray fraction | Maximum true residual | Peak RSS | Wall time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Two-field density | 5.13245734 → 2.99554153 | 0.400000 | 0.9478 | 9.96e−9 | 189,920 KiB | 13:16.38 |
| One-field sensitivity | 5.13245734 → 2.97228512 | 0.400000 | 0.9750 | 1.00e−8 | 196,040 KiB | 11:24.17 |

Both runs completed 20 updates and stayed within the 4 GiB cap. The maximum objective-history difference between mappings was 0.0324; final compliance differs by 0.78% relative. Two-field density ends with 2.72 percentage points less gray material, while one-field sensitivity has the lower final compliance. The two-field result reaches 2.98639 at update 14 before rising to 2.99554 at update 20; both runs remain move-bound at the 0.1 cap on update 20. Their quality and ranking remain unqualified without convergence and realized-solid checks.

## Verification and reproduction

The runner archived each original and resolved case, optimization history and summary, linear-solve trace, application timing, full VTU density output, GNU time report, and scale manifest under [`docs/assets/data/c3-filter-mapping-heat-3d-20/`](../docs/assets/data/c3-filter-mapping-heat-3d-20/); preliminary four-update outputs remain under [`docs/assets/data/c3-filter-mapping-heat-3d/`](../docs/assets/data/c3-filter-mapping-heat-3d/). Manifests identify the build and source state. The actual runs used `/usr/bin/time -v` and a shell `ulimit -v 4194304`, ran sequentially, and exited successfully.

Reproduce either 20-update configuration with `python3 tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --run-id RUN_ID --tier large_cpu --output-dir OUTPUT --output-cadence normal --manifest-output MANIFEST`, while setting the 4 GiB cap in the launching shell. The matched case inputs are [`two-field density`](../cases/c3-filter-two-field-density-heat-3d-20.json) and [`one-field sensitivity`](../cases/c3-filter-one-field-sensitivity-heat-3d-20.json); the four-update cases remain available as preliminary screens.
