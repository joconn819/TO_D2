# Conservative heat-flux recovery

The rectangular Q1 recovery tool constructs one integrated, oriented flux
per face. Interior raw fluxes average the two cell gradients. Insulated
exterior faces are fixed at zero and sink faces remain free. A sparse
least-squares correction minimizes the unweighted Euclidean change in
face fluxes subject to each cell's integrated heat balance.

For the 96×64 two-hotspot full-density case, the raw sink rate is
1.22635004 against 1.375 generated. Recovery gives 1.375 within 4e−15
relative imbalance. For the optimized density the raw rate is 1.15602221
and the recovered rate is 1.375 within 6e−15. Maximum recovered cell
imbalances are below 1.1e−16 in both runs. These are conservation checks.
The correction does not establish local flux accuracy or a guaranteed
error bound, particularly across conductivity jumps.

The analytic uniform-source, full-sink test recovers the exact integrated
face fluxes on a rectangle. A separate heterogeneous test checks local
and global conservation. Run `python3 tests/test_recover_heat_flux.py`
with NumPy and SciPy. The [fine-grid archive](../docs/assets/data/heat-hotspot-96x64-20261224/)
contains full-density and optimized recovery results.

```sh
python3 benchmarks/recover_heat_flux.py cases/heat-two-hotspots-2d-fine-reference.json
```

Pass `--density` with a structured VTU to recover fluxes on a design field.
