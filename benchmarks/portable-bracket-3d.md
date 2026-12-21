# Portable 3D L-bracket stress pilot

The true-notch 3D Q1 bracket now offers `matrix_free` with `CGJacobi`.
The assembled direct solver remains the reference and default. Both paths
use the same mesh, traction, SIMP law, stress samples, density filter and MMA
updates. The portable operator handles the state and stress-adjoint solves
and integrates compliance energy in the execution space. Stress sampling,
response assembly, cross-energy contractions, filtering and MMA remain on
the host.

## Verification

The 20×20×2 box has 512 active cells and 2,673 displacement DoFs. The
nonuniform fixed-density comparison checks compliance, KS stress, both
density gradients and true residual against assembled direct solves.
The largest scaled gaps are shown below.

| Metric | Serial | CUDA |
| --- | ---: | ---: |
| Compliance | 1.12e−12 | 1.22e−12 |
| KS stress | 1.33e−12 | 1.60e−12 |
| Compliance gradient | 1.28e−10 | 1.54e−10 |
| Stress gradient | 2.19e−9 | 2.76e−9 |
| True residual | 9.17e−11 | 9.46e−11 |

The scale for each gap is `max(1, abs(reference))`. The two-update case
also passes the Serial/CUDA audit. Maximum relative compliance and stress
differences are 5.61e−14 and 6.55e−13. Maximum absolute density difference
is 1.03e−13. All history residuals are below 1e−10 and both volume and
sampled stress constraints pass. The runs stop at the update limit.

The Serial and CUDA app runs took 1.29 s and 0.87 s, with host peak RSS
67,548 and 293,812 KiB. A 100 ms device-wide sample on the RTX 4060 Laptop
GPU ranged from 1,298 to 1,414 MiB of 8,188 MiB. This includes other
device users and is a sampled maximum. These small runs include setup
and do not establish large-mesh throughput.

## Reproduce

```sh
python3 tools/topd2.py run cases/l-bracket-3d-portable-ks-stress.json \
  --executable build/repo-serial/projection-bin/topd2 --backend serial --output-dir build/bracket-3d-serial
python3 tools/topd2.py run cases/l-bracket-3d-portable-ks-stress.json \
  --executable build/repo-cuda/projection-bin/topd2 --backend cuda --output-dir build/bracket-3d-cuda
python3 tools/audit_portable_gmsh.py --dimension 3 build/bracket-3d-serial build/bracket-3d-cuda
```

Use the repository's serialized build instructions and put the CUDA
toolkit libraries on the library search path. The [raw evidence](../docs/assets/data/portable-bracket-3d-20261220/)
contains histories, fields, operator test output, parity and resource logs.
Source revision `ccfcf786` contains the implementation. Four focused CTests
pass on each build, including the refined assembled reference.

## Limits

The pilot remains bounded to its fixed geometry and material settings.
Larger portable meshes, full device-side stress sensitivities, convergence
and the complete Stage 5 option matrix remain unqualified.
