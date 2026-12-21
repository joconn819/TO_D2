# Portable Q1 heat integration

The new `matrix_free_portable` representation supports 2D and 3D Q1 heat
with CG or CG-Jacobi, automatic preconditioning and homogeneous Dirichlet
data. The existing `matrix_free` path retains its behavior. The 2D pilot
uses the imported L-shaped mesh with named sink and flux boundaries. The
3D pilot uses a generated box. State and adjoint solves use deal.II
Portable::MatrixFree and compliance energy is integrated in the execution
space. Right-hand sides, state transfers, response assembly, adjoint
contractions and boundary-flux diagnostics still use host data.

## Verification

The focused heat optimization test compares assembled and portable solves
with nonuniform conductivity. Values below are maximum scaled gaps using
`max(1, abs(reference))`.

| Check | Serial | CUDA |
| --- | ---: | ---: |
| 2D compliance | 2.05e−14 | 1.99e−14 |
| 2D KS temperature | 1.73e−13 | 1.73e−13 |
| 2D cell energy | 3.03e−9 | 3.03e−9 |
| 2D temperature gradient | 2.92e−9 | 2.92e−9 |
| 3D compliance | 0 | 3.05e−16 |
| 3D mean temperature | 4.54e−14 | 4.52e−14 |
| 3D cell energy | 3.15e−12 | 3.15e−12 |
| 3D temperature gradient | 2.84e−12 | 2.84e−12 |

Two-update case audits check objective history, design ordering, volume and
true residuals. Maximum Serial/CUDA design differences are 1.33e−14 (2D)
and 1.61e−15 (3D). Maximum true residuals are 9.23e−11 and 1.32e−14.
The 2D Serial/CUDA runs took 0.36/0.69 s at 68,596/302,836 KiB peak host RSS.
The 3D runs took 0.26/0.56 s at 67,944/303,728 KiB. These small runs include
startup and do not establish throughput or convergence.

## Reproduce

Build `topd2` and `test_heat_optimization` with the repository's serialized
build instructions. Run the test with `serial` in the Serial build and
`cuda` in the CUDA build. Set the CUDA toolkit library path as needed.

```sh
python3 tools/topd2.py run cases/heat-l-shaped-portable-32x32.json --executable build/repo-serial/projection-bin/topd2 --backend serial --output-dir build/portable-heat-serial
python3 tools/topd2.py run cases/heat-l-shaped-portable-32x32.json --executable build/repo-cuda/projection-bin/topd2 --backend cuda --output-dir build/portable-heat-cuda
python3 tools/audit_portable_heat.py build/portable-heat-serial build/portable-heat-cuda heat-l-shaped-portable-32x32 --cells 768 --updates 2 --volume 0.3
python3 tools/topd2.py run cases/heat-portable-3d-8x6x4.json --executable build/repo-serial/projection-bin/topd2 --backend serial --output-dir build/portable-heat-3d-serial
python3 tools/topd2.py run cases/heat-portable-3d-8x6x4.json --executable build/repo-cuda/projection-bin/topd2 --backend cuda --output-dir build/portable-heat-3d-cuda
python3 tools/audit_portable_heat.py build/portable-heat-3d-serial build/portable-heat-3d-cuda heat-portable-3d-8x6x4 --cells 192 --updates 2 --volume 0.4
```

[Raw evidence](../docs/assets/data/portable-heat-q1-20261220/) includes
histories, designs, resolved cases, diagnostics and test logs. Larger
meshes, broader option coverage and transfer profiling remain open.
