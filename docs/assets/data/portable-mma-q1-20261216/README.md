# Portable constrained MMA evidence

`identity` uses the identity density map. `stack` uses radius 0.2, beta 4,
robust offset 0.05, phase-field regularization and RAMP continuation from
0 to 3 over five updates. Both use Jacobi and MMA. Each directory contains
Serial and CUDA logs, fields, timing records and parity checks. The stack
also contains the independent field audit. Source revision `b5285b7`
identifies the compiled implementation; launch metadata includes the dirty
worktree flag. Executable hashes are recorded in the execution files.
