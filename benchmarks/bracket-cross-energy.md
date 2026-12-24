# Portable bracket cross-energy contraction

The 3D bracket saves state strains at quadrature points on the execution
space and contracts them with the adjoint there. The state still returns
to the host for stress sampling and adjoint RHS assembly. Cell energies
and cross-energies each return to the host.

The 20×20×2 two-update CUDA profile records 64,152 solve D2H bytes,
down from 128,304. The cross-energy region adds 12,288 D2H bytes.
The [profile](../docs/assets/data/bracket-cross-energy-20261223/profile.json)
records three strain saves and three cross-energy contractions. Serial
and CUDA bracket reference, principal-stress and optimization tests pass.

The 40-update CUDA run passes independent final stress and compliance
reassembly. Its sampled peak is 173.30372 against 174.23949. The changed
contraction order can change the optimization trajectory. The
[final audit](../docs/assets/data/bracket-cross-energy-20261223/audit.json)
records the exact checks. The remaining work is device stress sampling
and adjoint RHS assembly, followed by transfer and parity checks.
