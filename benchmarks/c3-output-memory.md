# Large-grid density output and realization

The output audit covers final density output on or off and in-memory
realization on or off. The new elasticity runs add the combination of final
density output with realization enabled, completing all four modes on the
512×256 and 64×32×32 elasticity grids. Their density VTUs were parsed as XML,
and both runs produced validated solids and independent solid reanalyses.

## Final density output with realization

Both 20-update cases used one thread and a 4 GiB per-process address-space
cap. They use the high-cost robust projection and phase-field stack.

| Grid | Runner wall s | App peak RSS MiB | Solid free residual | Balance error | Density VTU |
| --- | ---: | ---: | ---: | ---: | --- |
| Elasticity 512×256 | 415.1 | 210.8 | 2.66e−10 | 3.48e−11 | Valid XML |
| Elasticity 64×32×32 | 321.0 | 401.9 | 5.32e−11 | 2.40e−11 | Valid XML |

The target volume is 0.4 and the optimization residuals pass the 1e−8 gate.
Solid force balance passes 1e−8. Each case stops at its 20-update budget.
Runner time includes the optimization, geometry processing, and reanalysis.
The RSS column is measured for the optimization application by GNU time.

The [combined-mode archive](../docs/assets/data/c3-output-memory-final-realization-20261215/summary.json)
contains the cases, manifests, histories, compressed density VTUs, realization
records, and solid responses. The complete output matrix is in its
[`coverage.json`](../docs/assets/data/c3-output-memory-final-realization-20261215/coverage.json).

## Realization without density output

Four 20-update cases used the in-memory physical density path with realization
enabled and density output disabled. All produced validated watertight solids
and successful solid reanalyses.

| Grid | Runner wall s | App peak RSS MiB | Solid free residual | Balance error |
| --- | ---: | ---: | ---: | ---: |
| Elasticity 512×256 | 764.7 | 210.6 | 2.66e−10 | 3.48e−11 |
| Elasticity 64×32×32 | 777.1 | 401.4 | 5.32e−11 | 2.40e−11 |
| Heat 512×256 | 153.3 | 147.6 | 7.83e−12 | 8.24e−12 |
| Heat 40³ | 455.7 | 122.6 | 1.62e−11 | 7.28e−13 |

The [no-density archive](../docs/assets/data/c3-output-memory-20261215/summary.json)
contains the manifests, histories, realization records, and solid responses.
Large STL and profile files are compressed. Their uncompressed SHA-256 hashes
are recorded in the summary.

## Coverage and limits

The manifest scan finds all 128 defined scientific option pairs on each of
the four canonical large grids. It now records all four density-output and
realization combinations for both elasticity dimensions and both heat
dimensions. Checkpoint on/off is covered for 2D elasticity. The current
checkpoint implementation supports only single-load 2D elasticity cantilever
MMA/RAMP runs without projection or regularization, so heat and 3D manifests
record checkpoint off only.

Reproduce the combined elasticity cases with

```sh
python3 tools/c3_run_outputs.py cases/c3-output-memory-final-realization OUTPUT \
  --executable build/repo-serial/verified-bin/topd2
python3 tools/c3_archive_outputs.py OUTPUT ARCHIVE
```

Each case has a 3,600-second limit and a 4 GiB address-space cap. These
fixed-budget switch probes qualify output paths and resource use. They do not
establish optimizer convergence.
