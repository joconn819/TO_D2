# Elasticity SAND · 16×8 two-load warm-start convergence

This one-update SAND_SQP run starts from the final density of the archived 999-update 16×8 two-load diagnostic. The shared density is validated on the same 16×8 design grid, and both displacement states are recomputed from the PDEs before optimization. It stops feasible and stationary at 9.65e−7. Reproduce with this case and `initial-design.json`; this is a warm-start convergence result, not convergence from the uniform start.
