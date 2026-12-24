# Warm-started 3D principal-stress constraint

The 3D bracket accepts an optional case-relative
`optimization.initial_design_file` CSV with contiguous
`active_design_index,design_value` rows. Values are design variables in
the bracket's x-fastest active-cell order. The runner stages the file
with the outputs. The model filters the design before checking volume and
stress feasibility. Invalid sizes, values and infeasible starts are rejected.

The [initial design](../cases/l-bracket-3d-max-principal-stress-start.csv)
comes from the two-update conservative maximum-principal objective run.
The [warm case](../cases/l-bracket-3d-maximum-principal-warm-40.json)
uses an upper bound of 148 on conservative KS. The uniform start violates
that bound, while the warm start has KS 127.5381 and compliance 8396.40.

After 40 updates, Serial reaches compliance 4696.34, KS 147.9978 and
sampled maximum 147.1079. CUDA reaches 4700.31, KS 147.9956 and sampled
maximum 147.1549. Independent Q1 reanalysis agrees within 5e−13 relative.
The maximum density gap is 0.000391 and fails the 1e−6 parity gate.
Both runs stop at the iteration limit. This is a sampled stress bound
for the density model and does not certify a realized solid.

```sh
export TOPD2_ELASTICITY_COLORING=1 OPENBLAS_NUM_THREADS=1
python3 tools/topd2.py run cases/l-bracket-3d-maximum-principal-warm-40.json \
  --executable BUILD/projection-bin/topd2 --backend serial --output-dir OUT/serial --no-realization
# Repeat with the CUDA build and backend into OUT/cuda.
python3 benchmarks/audit_bracket_warm_start.py OUT
```

The [archive](../docs/assets/data/bracket-warm-start-20261224/) records
the runs and audit. The audit also independently checks the starting
response against the source density. The restart uses design variables
and initializes a new MMA state.

## Minimum principal stress

The corresponding lower-bound case uses a two-update minimum-principal
objective to generate its initial design. Its conservative KS starts at
−102.1847 against a lower bound of −125.5. After 40 updates, Serial
reaches compliance 4208.04 and sampled minimum −124.4655. CUDA reaches
4244.61 and −124.4935. Both independent checks pass. The maximum density
gap is 0.00359 and the trajectory parity gate remains open.

The [minimum archive](../docs/assets/data/bracket-warm-minimum-20261224/)
contains the source and final fields. Recheck with

```sh
python3 benchmarks/audit_bracket_warm_start.py OUT --mode minimum \
  --source-density SOURCE.density.csv
```
