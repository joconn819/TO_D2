# Portable imported-bracket elasticity

The 2D Q1 true-notch bracket case can select `matrix_free` with `CG` or
`CGJacobi`. The default remains assembled. The portable operator uses the
imported mesh, the original boundary constraints and load, and the same SIMP
and density filter. The build's default execution space runs the operator.
Use the Serial build with `--backend serial` and the CUDA build with
`--backend cuda`.

The state and operator remain in the execution space through CG and residual
correction. Compliance energy is integrated there. Compliance-only solves
avoid copying the state to the host. Stress sampling, stress right-hand-side
assembly, and the stress contraction still use host data. The Jacobi diagonal
is reused for the stress adjoint at each design. Filtered densities and
sensitivities still cross the host boundary.

## Checks

The 20×20 bracket contains 256 active cells and 594 displacement DoFs.
An assembled direct reference is compared with the portable plane-stress
state, KS response, and filtered objective and stress derivatives. A
nonuniform plane-strain field also checks unpreconditioned CG. Both backends
pass the focused test, including two repeated optimization updates.

| Maximum relative or scaled gap | Serial | CUDA |
| --- | ---: | ---: |
| Plane-stress compliance | 3.45e−12 | 3.45e−12 |
| KS stress | 3.02e−12 | 3.06e−12 |
| Objective gradient | 7.56e−10 | 7.52e−10 |
| Stress gradient | 3.02e−9 | 2.99e−9 |
| Plane-strain gradient | 1.05e−9 | 1.02e−9 |

Gradient gaps use `abs(a-b)/max(1,abs(reference))`. The case-runner smoke test
uses two updates, a 1e−10 residual gate and a 0.4 volume target. Maximum
Serial/CUDA differences are 1.14e−14 relative for compliance, 4.53e−14
relative for stress and 2.84e−13 absolute for density. The highest recorded
residual is 9.95e−11. The run stops at its update limit.

The RTX 4060 Laptop GPU has 8,188 MiB reported memory. A separate sampled
case run recorded device-wide memory from 1,299 to 1,415 MiB at 100 ms
intervals, including other device users. This is a sampled device-wide
maximum. Serial and CUDA case wall times were 0.31 s and 0.70 s, with peak
host RSS of 65,684 and 295,648 KiB. These small-case timings include setup
and are unsuitable for a throughput comparison.

## Reproduce

Build with the repository's serialized 4 GiB compilation limit, then run
the example with each matching executable.

```sh
python3 tools/topd2.py run cases/l-bracket-20x20-portable-ks-stress.json \
  --executable build/repo-serial/projection-bin/topd2 --backend serial --output-dir build/bracket-serial
python3 tools/topd2.py run cases/l-bracket-20x20-portable-ks-stress.json \
  --executable build/repo-cuda/projection-bin/topd2 --backend cuda --output-dir build/bracket-cuda
python3 tools/audit_portable_gmsh.py build/bracket-serial build/bracket-cuda
```

CUDA runs need the configured toolkit libraries on the library search path.
The [raw evidence](../docs/assets/data/portable-gmsh-elasticity-20261220/)
contains histories, fields, test logs and resource records. Source revision
`e4fbcccb` contains the implementation. The original builds preceded the
commit and included the same operator sources. A subsequent CMake cleanup
removed unused sources from an unrelated solid-reanalysis test target.

## Limits

This qualifies a small 2D imported Q1 elasticity path. The 3D bracket stress pilot has a separate
[portable comparison](portable-bracket-3d.md). Heat integration, full device-side stress
sensitivities, larger imported meshes and the complete option and scale
matrix remain open.
