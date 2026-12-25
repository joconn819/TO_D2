# Native 3D L-bracket with separate stress and displacement loads

The [case](../cases/l-bracket-scoped-stress-displacement-3d.json) uses
the true-notch 1×1×0.2 bracket. A downward resultant on the inner edge
supplies compliance and the stress constraint. A separate horizontal
resultant on that same patch supplies the displacement magnitude at
(0.8, 0.2, 0.1). The two states share the stiffness matrix and density.
MMA receives the volume, stress and displacement inequalities separately.

The 3D pilot requires a unit downward primary load, a single other
resultant on the same patch, and a point magnitude bound. It supports
assembled Serial solves and the portable matrix-free backend. It does
not support solid reanalysis for this scoped case. The conservative KS
bound covers the sampled stress region. It excludes the existing
support, notch and load neighborhoods.

## Bounded result

After 10 updates, compliance changes from 8335.10 to 4163.33. The
conservative KS stress is 178.2751 against 178.3361, and displacement is
1304.7633 against 2300. Volume is 0.3998094 against 0.4. The displacement
bound is inactive at the final field. The run reaches its update cap and
does not establish stationarity or mesh convergence.

The native regression checks the displacement adjoint against central
differences, compares assembled and portable gradients, verifies load
isolation, rejects an infeasible initial displacement bound and checks
that tightening the stress bound affects the update. Independent SciPy
reassembly matches both backend responses within 1.1e−12 relative.
The maximum Serial/CUDA density difference is 1.9e−11.

[Independent audit](../docs/assets/data/scoped-bracket-3d-20261225/independent-audit.json)
· [Serial constraint history](../docs/assets/data/scoped-bracket-3d-20261225/serial.response-constraints.csv)
· [Serial density](../docs/assets/data/scoped-bracket-3d-20261225/serial.density.csv)

![3D bracket exterior density](../docs/assets/data/scoped-bracket-3d-20261225/bracket.svg)

## Active transverse displacement bound

The [transverse Z case](../cases/l-bracket-scoped-stress-displacement-3d-transverse-z.json)
uses an out-of-plane load and measures displacement at (0, 0.45, 0.1).
The downward stress state remains unchanged. After 10 updates, Serial
compliance is 4538.01, conservative KS stress is 178.1943 against
178.3361, displacement is 195.5152 against 200, and volume is 0.399708.
A matched run with the displacement bound relaxed to 1,000,000 reaches
displacement 855.6553 and compliance 4163.33. The bound changes the
design and limits the attainable compliance in this fixed-budget run. The maximum density difference is 0.13471.

The independent reassembly agrees within 2.7e−12 relative and the
maximum Serial/CUDA density difference is 8.5e−10. These runs reach the
update cap and do not establish stationarity or mesh convergence.

[Independent audit](../docs/assets/data/scoped-bracket-3d-z-20261225/independent-audit.json)
· [Constraint history](../docs/assets/data/scoped-bracket-3d-z-20261225/serial.response-constraints.csv)
· [Final density](../docs/assets/data/scoped-bracket-3d-z-20261225/serial.density.csv)

## Reproduction

```sh
ulimit -v 4194304
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
CASE=cases/l-bracket-scoped-stress-displacement-3d.json
for backend in serial cuda; do
  python3 tools/topd2.py run "$CASE" --backend "$backend" --executable "build/repo-$backend/projection-bin/topd2" --output-dir "/tmp/scoped3-$backend" --no-realization
done
P=l-bracket-scoped-stress-displacement-3d
build/reference-venv/bin/python benchmarks/audit_scoped_bracket_3d.py "/tmp/scoped3-serial/$P" "/tmp/scoped3-cuda/$P"
```

For the active bound, replace the case and prefix with
`cases/l-bracket-scoped-stress-displacement-3d-transverse-z.json` and
`l-bracket-scoped-stress-displacement-3d-transverse-z`. The audit also
accepts `--case` with that case path.

Check the archived active and relaxed results with

```sh
python3 benchmarks/check_scoped_bracket_3d_bounds.py docs/assets/data/scoped-bracket-3d-z-20261225
```

The relaxed control changes only the displacement upper bound. To rerun it,
copy the transverse-Z case to a temporary JSON file and set its
displacement constraint's `upper_bound` to 1000000, keeping its scale at 200.
