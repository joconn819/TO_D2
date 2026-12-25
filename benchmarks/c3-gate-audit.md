# Stage 2.C.3 gate audit

The [audit](../docs/assets/data/c3-gate-audit-20261224/audit.json) reads
existing scale manifests and convergence archives. It launches no solves.
Each of the four large grids has 164 covered scientific option pairs and
zero missing pairs under the declared pair inventory. Solver paths are
listed separately. Pair coverage does not establish coverage of every
possible full option stack.

The extended 2D elasticity default and stress runs stopped at 750 and
350 updates with maximum design changes 0.05205 and 0.1. The extended
2D heat default and stress runs stopped at 1,600 and 550 updates with
changes 0.02881 and 0.1. All pass the recorded residual and volume gates.
The 3D elasticity default reached the 0.01 change tolerance at update 267
and its repeat matched. The 3D heat default and stress runs reached
tolerance in the earlier archive.

The high-cost 3D elasticity repeat reached the 60-update cap. The plain-CG
large 2D elasticity initial solve reached its 3,000-iteration cap.
These outcomes remain unqualified. The audit preserves those stop
conditions and does not launch additional runs.

```sh
python3 tools/audit_c3_gates.py --output /tmp/c3-gates.json
```
