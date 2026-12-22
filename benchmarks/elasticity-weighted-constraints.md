# Weighted responses on a two-load cantilever

The generated 2D NAND MMA cantilever supports weighted displacement and
KS stress constraints over multiple load cases. Each load has its own
state and adjoints. The response is the weighted sum of the per-load
projections or per-load KS values. The KS value is computed over that
load's quadrature samples. The implementation applies the same weights
to the corresponding total design gradients. The volume bound is shared.

The 8×4 case uses upper and lower traction patches with weights 0.35 and
0.65. After 40 updates, both backends reach displacement −25.000004,
weighted KS stress 2.500000, and volume 0.4. The independent Q1 checker
evaluates each load and checks the weighted responses at initial and final
density. The largest final response discrepancy is 1.8e−8 relative.

Each backend records 82 state solves and 82 solves for each adjoint.
The state is shared by the two response adjoints for each load.
The history comparison agrees within 1e−12 scaled compliance error,
and the exported density fields match at VTU precision.

The [evidence](../docs/assets/data/elasticity-weighted-constraints-20261221/)
includes per-load reference responses, histories, solve records and resource
logs. Run the checker with the reference Python environment, the case file
and the output prefix as documented in the combined-constraints report.
The comparison is a bounded integration check. The [scope study](elasticity-load-scopes.md) adds named and worst-case
limits and identifies intermediate stress violations in this weighted run.
