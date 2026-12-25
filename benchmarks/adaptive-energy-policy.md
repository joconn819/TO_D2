# Discrete energy-controlled refinement

The local-transfer case runner supports `adaptive_energy` for heat and
elasticity in 2D and 3D. Set
`analysis_refinement.relative_energy_tolerance` to a value in (0, 1).
The [heat example](../cases/local-heat-adaptive-energy.json) uses 0.05.

At each design evaluation the policy solves the uniform once-refined Q1
reference and computes centered patch scores on the coarse mesh. It tries
successively larger prefixes of the ranked parents, starting at one quarter
in 2D or one eighth in 3D. The prefix doubles until the relative squared
energy error meets the tolerance. The uniform reference is the final fallback.
The case history records the error, reference compliance, trial count and
selected parents.

For the same coefficient field, load and homogeneous essential conditions,
the selected Q1 space is nested in the uniform Q1 space. Galerkin
orthogonality gives

```
||u_uniform - u_selected||_A² / ||u_uniform||_A²
  = (J_uniform - J_selected) / J_uniform
```

Here J is compliance and the denominator is positive. This measures error
relative to a finite uniform reference. It gives no continuum error bound.
The gradient is taken on the selected mesh and selection can change with
the design. Optimized convergence is still open.

The reference solve and patch pilot run at every evaluation. This policy is
a bounded verification tool for the supported local-transfer cases, with at
most 512 design cells and standard left boundary conditions. The 3D local
grid limit is 216 cells. Its cost can exceed uniform analysis.

```sh
python3 tools/topd2.py run cases/local-heat-adaptive-energy.json --backend serial \
  --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/adaptive-energy
```

The [example history](../docs/assets/data/adaptive-energy-20261224/history.csv)
uses the first four ranked parents and reports relative squared errors of
2.75–3.13%. A [tighter 2% run](../docs/assets/data/adaptive-energy-20261224/tighter-history.csv)
expands to eight parents at the initial evaluation and reports 0.995%.
Serial and CUDA builds pass the case-runner tolerance, expansion and
checkpoint replay tests for both physics and dimensions.
