# Regional materials on the imported L-bracket

The 20×20 true-notch mesh contains 256 active Q1 cells. The fixture splits
the foot and upright at y = 0.4 into physical groups `Foot` and `Upright`.
The case assigns Young’s modulus and Poisson ratio through `material_table`
using these group names. Unlisted groups use the base material. The input
keeps the existing top support, inner load, filter and stress sampling region.

The assembled and portable operators use the same cellwise constitutive law.
Compliance sensitivities use each cell’s stiffness. The plane-stress KS
adjoint includes the local modulus and Poisson ratio in both the explicit
stress derivative and the state derivative. The case supports the existing
MMA path with an optional sampled KS constraint. The normalized KS value
is not an upper bound on the sampled maximum.

## Verification

An independent SciPy Q1 assembly checks the initial compliance, KS response,
and all 256 filtered design sensitivities. Across Serial and CUDA, assembled
and portable responses and gradient vectors differ by at most 3.1e−11 in
relative norm. Independent directional finite differences agree within
2.5e−7 relative. Four three-update case runs agree within 3.4e−12 in the
combined response and density comparison. All runs stop at the iteration
limit. These checks establish wiring and derivatives for this fixture;
convergence and 3D imported brackets remain open. The subsequent
[solid report](gmsh-bracket-solid-materials.md) covers 2D regional realization.

The [archived runs and checks](../docs/assets/data/gmsh-bracket-materials-20261221/)
include histories, densities, resolved inputs and reference errors.

## Reproduce

Build both application targets using the serialized commands in AGENTS.md.
With NumPy and SciPy available, run the following for each backend, adding
`--portable` for the portable operator.

```bash
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
export LD_LIBRARY_PATH=/home/justin/.local/cuda-13.3/lib64:${LD_LIBRARY_PATH:-}
build/reference-venv/bin/python benchmarks/l_bracket_material_reference.py \
  --backend serial --executable build/repo-serial/projection-bin/topd2
python3 tools/topd2.py run cases/l-bracket-20x20-regional-materials.json \
  --backend serial --executable build/repo-serial/projection-bin/topd2 \
  --output-dir /tmp/bracket-materials
python3 benchmarks/check_l_bracket_material_runs.py \
  docs/assets/data/gmsh-bracket-materials-20261221
```

The mesh is reproducible with `python3 benchmarks/make_l_bracket_material_mesh.py`.
For portable case runs set `operator_representation` to
`matrix_free_portable` and `linear_solver` to `CGJacobi`.
