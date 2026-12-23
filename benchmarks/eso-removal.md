# Removal-only ESO on the 80×40 cantilever

The filtered pilot reaches 1,280 cells at update 30, saving two unchanged
updates. Compliance rises from 1.43106 to 3.33558. The field has two
four-neighbor components. Identity mapping gives 3.00948 but leaves
55 components. Neither qualifies as a connected solid. The experimental
connected BESO control finishes with one component and compliance 5.05975
at 32 updates. These are density responses only.

The removal budget is the floor of cell count times the smaller of the
move limit and 2%. Clamp and intersected traction cells cannot be removed.
The history reports changed cells divided by total cells. The first
target count ends the run, including update zero for a full-volume target.
The four-update control retains 92%. With a 1.3% move and 41.32% target,
46 updates retain 1,322 cells (41.3125%). All six histories pass backend
parity with identical exported fields. The assembled solves remain on the host.

Run under a 4 GiB cap with single-thread settings from the repository root.

```sh
python3 benchmarks/check_eso_removal.py /tmp/eso-serial serial
python3 benchmarks/check_eso_removal.py /tmp/eso-cuda cuda
```

The standalone CTest target `eso` exercises the update without a state
solve. Eight cells with two mandatory endpoints and a two-cell removal
budget follow counts 8 → 6 → 4 → 3 → 3. The first tie breaks by cell
index. Reversing the ranking cannot restore removed cells. Invalid rates,
volumes, sensitivities, masks, aliased outputs and infeasible mandatory
counts must throw. The Serial build and both execution spaces in the
CUDA build pass.
