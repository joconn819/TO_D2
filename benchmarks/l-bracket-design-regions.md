# Named materials, mounting pads and a clearance on the L-bracket

The [40² case](../cases/l-bracket-40x40-design-regions.json) assigns a
role to every physical cell group and refers separately to the materials
`alloy` and `insert`. The default material covers unassigned properties.
The support and traction edges keep a solid pad 0.025 m deep. A 0.1 m
square at the lower right is reserved for clearance. The 0.36 m² removed
corner is absent from the finite element model.

| Group | Role | E, GPa | ν | Cells on 40² / 80² |
|---|---|---:|---:|---:|
| Foot | Design | 77 | 0.30 | 622 / 2,488 |
| Upright | Design | 70 | 0.25 | 368 / 1,472 |
| Pads | Fixed solid | 63 | 0.20 | 18 / 72 |
| KeepOut | Fixed void | 70 before interpolation | 0.25 | 16 / 64 |

The optimization has 990 or 3,960 variables. Fixed values of 1 and 0.001
contribute to neighboring filtered rows and are restored after filtering.
Only design rows count toward the 40% area constraint. The adjoint masks
fixed rows before the filter transpose, then gathers only free columns.
MMA subtracts the fixed contribution from its linear budget. Feasibility
is checked at the lower bounds. Keep-outs on a load or clamp are rejected.
The design area is 0.61875 m², the design material budget 0.2475 m² and
the fixed pads 0.01125 m². Total material at budget is 0.25875 m².

## Refinement and sharp stress

The [80² target](../cases/l-bracket-80x80-design-regions.json) uses
the same physical dimensions, filter radius 0.036 m and plane-stress
load of −200 kN. Transferring raw variables to four children gave 40.0694%
filtered volume. The transfer now checks region IDs, roles, materials
and attachments, then scales the free variables toward their lower bounds
if necessary. Both fine starts have 40% physical volume. The compact restart
file stores only design values in increasing structured y, then x order.
Reading it back reproduces final compliance to printed precision.

| Grid and backend | Updates | Density compliance | Solid cells at 0.5 | Budget threshold | Budget cells including pads | Solid compliance | Peak, MPa |
|---|---:|---:|---:|---:|---:|---:|---:|
| 40² Serial | 58 | 128.6368 | 420 | 0.545946 | 414 | 107.6177 | 17.164 |
| 40² CUDA | 58 | 128.6368 | 420 | 0.545946 | 414 | 107.6177 | 17.164 |
| 80² Serial | 214 | 129.0620 | 1,664 | 0.526594 | 1,656 | 104.9779 | 23.150 |
| 80² CUDA | 222 | 129.0618 | 1,664 | 0.525516 | 1,656 | 104.9621 | 23.099 |

The density runs reached 0.01 maximum design change. At 0.5, both builds
give identical masks and STL bytes on each grid but exceed the budget.
For the budget columns the benchmark chooses a threshold midway between
the last included and first excluded free densities. It rejects ties that
prevent an exact selection. No attachments were added. These solids
retain 396 or 1,584 design cells and preserve all pads and clearances.
The fine budget masks differ at two cells. Four Gauss samples per
retained cell include the notch. These peaks remain mesh sensitive.

The [separate conservative stress case](../cases/l-bracket-40x40-regional-ks-stress.json)
uses unit loading, scaled moduli, a 0.075 filter and a 0.001 stiffness
floor. After 100 updates its 3,616 interior samples give a peak of 30.96036
and conservative KS of 32.71834 against 32.71891 on both builds. All 101
states meet feasibility and residual tolerances. This is an iteration-limited
density result. The bound excludes neighborhoods of the notch, load and clamp.

[Independent assembly and restart checks](l_bracket_region_reference.py)
give relative discrepancies below 3.1e−11 for compliance and stress on the
saved designs and both solid selections. Directional gradient discrepancies
are below 1.24e−5 for stress, 1.49e−6 for compliance and 4.1e−9 for volume.
[Archived fields and reports](../docs/assets/data/bracket-regions-20261222/)
include the compact raw starts, named materials, region maps and masks.

## Reproduce

Use the repository builds with one thread and 4 GiB virtual memory.
Run each backend in a separate directory. The fine case takes the generated
start by a path relative to the case. The script below keeps that file
and the temporary case outside the repository.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
b=serial
exe=build/repo-$b/projection-bin/topd2
d=/tmp/regional-review/$b
mkdir -p "$d/refined"
python3 tools/topd2.py run cases/l-bracket-40x40-design-regions.json \
  --backend "$b" --executable "$exe" --output-dir "$d" --raw-design-output "$d/raw.json"
python3 tools/topd2.py run cases/l-bracket-40x40-regional-ks-stress.json \
  --backend "$b" --executable "$exe" --output-dir "$d/ks"
python3 tools/refine_bracket_regions.py --source cases/l-bracket-40x40-design-regions.json \
  --raw "$d/raw.json" --target cases/l-bracket-80x80-design-regions.json --output "$d/refined/start.json"
python3 - "$d/refined" <<'PY'
import json, os, pathlib, sys
folder = pathlib.Path(sys.argv[1])
case = json.load(open("cases/l-bracket-80x80-design-regions.json"))
case["mesh"]["file"] = os.path.relpath(pathlib.Path("cases") / case["mesh"]["file"], folder)
case["optimization"]["initial_design_file"] = "start.json"
(folder / "case.json").write_text(json.dumps(case))
PY
python3 tools/topd2.py run "$d/refined/case.json" --backend "$b" --executable "$exe" \
  --output-dir "$d/refined" --raw-design-output "$d/refined/raw.json"
build/reference-venv/bin/python benchmarks/l_bracket_region_reference.py "$d" --n 40 --backend "$b" --executable "$exe"
build/reference-venv/bin/python benchmarks/l_bracket_region_reference.py "$d/refined" --n 80 --backend "$b" --executable "$exe"
```
