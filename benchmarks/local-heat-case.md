# Local heat analysis cases

The case runner supports a rectangular 2D heat design grid with row-major
roles. A role of 0 selects a design cell, 1 fixes solid conductivity, and -1
fixes the conductivity floor. The left edge is the sink and the source is
uniform. The density filter uses the physical design-grid spacing and radius.
The volume fraction covers design cells only.

The analysis schedule selects coarse Q1, uniform Q1 refinement, local Q1
refinement, global Q2, or selected hp. Local refinement splits the upper-right
half-by-half region. The hp policy also selects Q2 in the upper-right
quarter-by-quarter region. The design grid and role assignments remain fixed
through every transition.

The bounded case uses a projected-gradient update with a linear volume
projection. Its checkpoint records the design, history, and case identity.
The case runner writes a structured density VTU, design values, history, and
summary. The checkpoint replay test interrupts at the first local refinement
transition and compares the resumed artifacts byte for byte.

```sh
python3 tools/topd2.py run cases/local-heat-transfer.json --executable build/repo-serial/verified-bin/topd2 --output-dir /tmp/local-heat
python3 tools/topd2.py run cases/local-heat-transfer.json --executable build/repo-serial/verified-bin/topd2 --output-dir /tmp/local-heat-partial --checkpoint-file /tmp/local-heat-checkpoint.json --stop-after-iteration 2
python3 tools/topd2.py run cases/local-heat-transfer.json --executable build/repo-serial/verified-bin/topd2 --output-dir /tmp/local-heat-resumed --resume-from /tmp/local-heat-checkpoint.json
```

This path uses a left sink, a uniform source, SIMP exponent 3, and fixed
geometric refinement regions. It does not yet provide an error estimator or
arbitrary boundary tags.

## Policy comparison

The 8×8 case runs each policy for 40 updates on the same design grid.
The table evaluates the uniform policy's final design on each analysis mesh.

| Policy | Analysis cells | DoFs | Frozen compliance | Difference from uniform |
|---|---:|---:|---:|---:|
| Coarse Q1 | 64 | 81 | 1.93726 | 3.55% |
| Local Q1 | 112 | 137 | 1.96015 | 2.41% |
| Selected hp | 112 | 193 | 1.96399 | 2.22% |
| Uniform Q1 | 256 | 289 | 2.00849 | Reference |
| Global Q2 | 64 | 289 | 2.03221 | 1.18% |

The separately optimized designs all produce valid threshold-0.5 solids.
Each has area 0.40625 after adding four sink attachment cells, and their
realized cell masks match the uniform policy. This coarse threshold can
hide density differences. The 40 updates are a fixed budget.

The [comparison archive](../docs/assets/data/local-heat-policy-comparison-20261215/summary.json)
includes measurements and executable and case hashes. Its directory also
contains the histories, density fields, profiles, and STLs. Reproduce it with

```sh
ulimit -v 4194304
python3 tools/compare_local_heat_policies.py --case cases/local-heat-policy-comparison.json --executable build/repo-serial/verified-bin/topd2 --output /tmp/local-heat-comparison
```
