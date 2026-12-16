# Connected BESO solid screen at 512×256

The current connected BESO update was run for 35 updates on the 2D cantilever,
with a centered 20% load patch, 40% target volume, linear SIMP, a 0.01875 m
one-field sensitivity filter, and assembled CG-SSOR. The run used one thread,
a 4 GiB address-space cap and a 3,600 s timeout. The app completed in 774.3 s
with 216,465,408 bytes peak RSS. The scale collector originally rejected the
restored best design; it now verifies the selected history row and final
reanalysis trace. The recovered manifest records both the last history value
(2.70857) and the restored update 32 value (2.67941).

The realized solid contains 52,428 cells (volume fraction 0.3999938965), one
four-neighbor component, zero checkerboards, and all clamp/load attachments.
The watertight STL has relative volume error 1.49e−13. Independent solid
compliance is 2.699864, free residual 1.33e−10 and vertical force imbalance
2.52e−11. The maximum optimization residual is 4.995e−9. The 35-update
iteration stop does not establish convergence or topology quality.

## Equal-volume OC control

A matched 35-update OC/SIMP3 control uses the same mesh, load, filter radius,
and solver. The saved VTU threshold is 0.49345359206199646: sorting the
nonattachment cells and including the 308 mandatory attachment cells gives
exactly 52,428 retained cells. The threshold adds 194 attachment cells. Both
solids pass the same audit.

| Solid | Compliance | Exposed edges / solid cell | Width proxy p10 / median / p90 (cells) |
|---|---:|---:|---:|
| Connected BESO | 2.699864 | 0.182765 | 1 / 7.0 / 30.6 |
| OC/SIMP3 | 2.676069 | 0.089723 | 1 / 28.2 / 59.0 |

BESO compliance is 0.89% higher. The width proxy uses local maxima of the
Euclidean distance transform and has approximately one cell of uncertainty.
The OC solid has lower perimeter and a larger upper-tail width proxy. Both
optimizations are iteration limited, so these results do not establish a
converged quality ranking. OC solid free residual is 1.38e−10 and force
imbalance is 3.55e−12. See the [control archive](../docs/assets/data/beso-oc-control-512x256-20261216/)
and [comparison](../docs/assets/data/beso-oc-control-512x256-20261216/comparison.json).

The threshold and comparison can be reproduced from the saved fields and audits:

```sh
python3 tools/select_realization_threshold.py cases/beso-connected-solid-512x256-35-update.json /path/to/oc-control.vtu 52428
python3 tools/compare_beso_solids.py /path/to/beso-profile.json /path/to/beso-audit.json /path/to/oc-profile.json /path/to/oc-audit.json
```

The [archive](../docs/assets/data/beso-connected-solid-512x256-20261216/) includes
the case, history, audit, manifest, profile, reanalysis and compressed VTU/STL.
The index records uncompressed SHA-256 hashes. Audit the extracted files with:

```sh
python3 tools/audit_beso_realization.py profile.json realization.json reanalysis.json
```

Reproduce the optimization with `cases/beso-connected-solid-512x256-35-update.json`
and the recorded executable. The collector validates restored BESO output
against its selected history row and accepts its final solid-design solve.
