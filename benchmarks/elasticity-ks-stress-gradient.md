# Elasticity KS stress total-gradient checks

The assembled elasticity KS maximum von Mises evaluator returns an adjoint-eliminated total derivative with respect to the cellwise physical density. The focused regression compares its directional derivative with centered finite differences of the fully re-solved state and KS response.

| Case | Mesh | Material law | KS parameter | State adjoint relative residual | Directional relative error |
| --- | ---: | --- | ---: | ---: | ---: |
| Shifted plane-strain cantilever | 4×3 Q1 | SIMP, p=2.7 | 14 | 2.62e−15 | 1.07e−9 |
| Shifted plane-strain cantilever | 3×2 Q2 | RAMP, q=2.8 | 9 | 1.33e−14 | 3.28e−7 |

Both cases use nonuniform density, a clipped free-edge traction patch, and a deterministic density direction. They validate the total density gradient on small assembled meshes; they do not establish mesh convergence, optimizer convergence, general load-case coverage, or CUDA operator support. The focused CTest is `elasticity_ks_stress_total_gradient`.
