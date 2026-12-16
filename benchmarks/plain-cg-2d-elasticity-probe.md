# Plain CG 2D elasticity scale probe

The 512×256 Q1 cantilever with the native matrix-free CPU operator and
unpreconditioned CG fails before its first optimization update. On the initial
state solve, CG reached its 3,000-iteration cap with residual 0.0115762 against
the requested 5e−9 tolerance. The run stopped after 65.6 s and peaked at
183,451,648 bytes RSS. Case validation passed; this is a solver convergence
failure, not a completed optimization result.

The 20-update probe used one thread and a 4 GiB process address-space cap. Its
case, resolved inputs, manifest and stderr/resource traces are preserved in
[`c3-plain-cg-2d-20-20261216`](../docs/assets/data/c3-plain-cg-2d-20-20261216/scale-manifest.json).
This confirms that plain CG remains unqualified for this large 2D elasticity
path. Use CG-Jacobi or CGMG for the qualified matrix-free runs.
