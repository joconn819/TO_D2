# Current Stage 2.C.3 qualification

The [reconciliation](../docs/assets/data/c3-current-qualification-20261226.json)
checks the independent final-field audits and the strict true-residual
trace. The 2D default elasticity and heat cases pass their combined
change and projected-stationarity gates. The 3D spectral elasticity
transfer also passes its stationarity and feasibility checks.
Its initialization includes a preceding coarse and transferred solve.

The matched 20-update plain-CG comparison reaches a maximum true residual
of 4.98432e−9 against 5e−9, with a maximum of 32,193 linear iterations.
This qualifies the comparison workload and its linear solves.
The optimization itself stops at the comparison update limit.

The archived 2D stress-stack elasticity and heat runs still reach their
update limits with maximum design changes of 0.1. Their robust
projection, continuation and phase-field settings differ from the
qualified default cases. They require separate convergence evidence.
Scientific option-pair coverage is recorded in the
[historical gate audit](c3-gate-audit.md).

```sh
python3 tools/audit_c3_qualification.py --output /tmp/c3-qualification.json
```
