# Portable regularization evidence

Gradient, double-well and phase-field penalties use weight 0.01 and length
scale 0.1 on unit boxes. The three main runs use filter radius 0.2 and
projection beta 4; the fourth uses identity mapping and phase-field.
Each directory contains Serial/CUDA logs, fields, execution records and
an objective parity audit. Runs used the source committed as
`0c1286daf8f3a5f1bb98252be55d369676458ee5`; launch metadata retains the
working revision and dirty flag.

Centered differences compare the combined objective and volume gradients
with independently assembled compliance and a host penalty value.
