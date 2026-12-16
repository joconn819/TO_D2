# Optimizer family screen

The same 2×1 cantilever, load patch, material and 40-update budget are used
on 16×8 and 32×16 grids. An identity-map screen uses linear SIMP and zero
minimum design density for all six methods. A second screen uses a 0.15
physical filter: OC, MMA and GCMMA use two-field SIMP p=3; ESO, BESO and
connected BESO use one-field sensitivity mapping and binary p=1. Binary
initial designs differ from uniform continuous starts. The two groups solve
different optimization problems and cannot be ranked by their final
compliance alone.

All runs reach the fixed budget. The filtered 32×16 results are:

| Method | Initial | Final | Volume | Gray fraction | Solid compliance |
|---|---:|---:|---:|---:|---:|
| OC | 21.9251 | 5.3035 | 0.400000 | 0.611 | 3.486 |
| MMA | 21.9251 | 5.2546 | 0.400000 | 0.604 | 3.588 |
| GCMMA | 21.9251 | 5.2719 | 0.400000 | 0.609 | 3.635 |
| ESO | 1.4237 | 26.7270 | 0.398438 | 0 | 42.218 |
| BESO | 1.4237 | 5.9748 | 0.398438 | 0 | rejected |
| Connected BESO | 1.4237 | 3.7241 | 0.398438 | 0 | 3.790 |

The binary initial field is fully solid before volume evolution, so its
initial compliance is not a feasible baseline for the final volume. Solid
compliance uses full material after thresholding and attachment preservation;
it differs from the density response. All successful solid solves pass
residual and force balance checks. The 16×8 nonconnected methods fail
realization due to disconnected cells. The connected method exports a solid
but performs poorly at this budget. The 32×16 BESO boundary has a point
contact and is rejected. The identity-map screen also produces disconnected
threshold masks for all methods except connected BESO.

Both archives contain the resolved inputs, histories, solver traces, resource
measurements, geometry and solid results where available, and rejection logs.
The 40-update screen does not establish convergence or mesh independence.
Trust-region and interior-point methods are not registered in this build.

```sh
ulimit -v 4194304
python3 tools/run_optimizer_family_screen.py --source . --executable BUILD/topd2 --output OUT
python3 tools/run_optimizer_family_screen.py --source . --executable BUILD/topd2 --output OUT_FILTERED --filtered
```

Each command uses one thread and a 120 s limit per subprocess. See the
[identity screen](../docs/assets/data/optimizer-family-identity-20261216/summary.json)
and [filtered screen](../docs/assets/data/optimizer-family-filtered-20261216/summary.json).
