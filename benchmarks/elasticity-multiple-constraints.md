# Combined displacement and stress constraints

A generated 8×4 plane-strain cantilever minimizes compliance with one
volume bound, one signed point displacement projection and one conservative
sampled KS von Mises bound. NAND MMA receives three constraint rows.
The displacement direction is upward, with an upper bound of −24.
This signed bound deliberately limits displacement in the opposite sense
from the usual downward-deflection limit and makes both responses active
in this fixture.

The [independent checker](check_elasticity_multiple_constraints.py) assembles
a Q1 state, interpolates the point displacement and evaluates the stress
at the four Gauss points per cell. It checks both initial and final responses
and each final normalized residual. Forty updates give displacement near
−24.0001, KS stress near 2.5000 and volume near 0.4 on both backends.
The largest independent final-response relative gap is 2.7e−8.

Both runs use 41 state solves and 41 solves for each of the two adjoints.
The state is shared by the adjoints. Peak process RSS was about 66 MiB
on Serial and 282 MiB on CUDA. The CUDA optimizer update dominates this
tiny case. These timings include host-controlled dual bisections.

The default strict backend parity check fails. The maximum scaled
compliance history difference is 0.0081, the maximum design-change
difference is 0.0176 and the final density difference is 0.0172.
The bounded comparison records these differences. Final feasibility
passes separately. This is a fixed-budget integration check, and it
does not establish convergence or backend trajectory identity.

An earlier downward-projection bound of 45 with move limit 0.1 failed
the constrained dual feasibility gate. Several tighter initial bounds
also failed. The signed case above starts feasible and passes the gate.
The solver retains its hard failure on an unsatisfied dual gate.

Run the case on each backend using `tools/topd2.py run`, then pass the
output prefix to the checker with the reference Python environment.
Use `--compare OTHER_PREFIX` for the bounded history and density comparison.
The [measurements](../docs/assets/data/elasticity-multiple-constraints-20261221/)
include summaries, histories, fields, solve counts and resource logs.
