# 3D heat volume-to-sink optimized-density reference

## Classification

This is independent response verification for an internal 12×12×12 NAND heat
case. It is not the published 3D heat benchmark reproduction: the academic
source setup still needs to be matched. The saved optimizer result is also a
six-update fixed-budget design, not a converged or mesh-independent topology.

The case uses Q1 elements on a unit cube, uniform volumetric generation of 1,
a full zero-temperature sink on x-min, insulated remaining faces, conductivity
1, SIMP p=3, and conductivity floor 0.001. The initial design is uniform at
volume 0.4; the archived final field is reanalyzed as saved.

## Independent Q1 reference

`heat_volume_to_sink_3d_reference.py` assembles eight-node scalar hexahedra
using independent 2×2×2 Gauss integration, applies cellwise SIMP conductivity,
and solves the free nodal system with SciPy sparse direct factorization. It
uses the shared VTU reader only to decode and validate the structured density
field. Both reference solves ran sequentially with one BLAS/OpenMP thread and
a 2 GiB process cap.

| Field | TO_D2 thermal compliance | Independent response | Relative difference | Relative free residual | Heat balance error |
|---|---:|---:|---:|---:|---:|
| Uniform initial, density 0.4 | 5.124347505692208 | 5.124347505692149 | 1.16e−14 | 5.05e−14 | 1.10e−14 |
| Optimized final | 3.035381527026740 | 3.035381508104284 | 6.23e−9 | 2.50e−14 | 4.22e−15 |

Both systems have 2,197 temperature DoFs, including 169 constrained sink
DoFs. Integrated generation is 1.0 and the final sink reaction is
0.999999999999996. The final density mean is 0.40000000089; its archived VTU
SHA-256 is
`9df3b7fd262631d7b6198eb41347a33de02bff4aa369c447408ead1b2635f730`.

The comparison verifies the PDE response for this saved field. It does not
validate the optimizer gradient, convergence, filter sensitivity, or a
published 3D heat benchmark. The six-update optimization remains fixed-budget;
literature matching and mesh-refinement evidence remain open.

## Reproduction

Install `benchmarks/reference-requirements.txt`, then run the initial and final
phases sequentially:

```sh
python3 tests/run_with_memory_limit.py --memory-mib 2048 -- env \
  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  build/reference-env/bin/python benchmarks/heat_volume_to_sink_3d_reference.py \
  cases/heat-volume-to-sink-3d-realization.json \
  --run-summary docs/assets/data/heat-volume-to-sink-3d-realization/run.json \
  --phase initial --output initial-reference.json

python3 tests/run_with_memory_limit.py --memory-mib 2048 -- env \
  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  build/reference-env/bin/python benchmarks/heat_volume_to_sink_3d_reference.py \
  cases/heat-volume-to-sink-3d-realization.json \
  --density-field docs/assets/data/heat-volume-to-sink-3d-realization/density.vtu \
  --run-summary docs/assets/data/heat-volume-to-sink-3d-realization/run.json \
  --phase final --output final-reference.json
```

Archived machine-readable outputs are in
[`docs/assets/data/heat-volume-to-sink-3d-realization/`](../docs/assets/data/heat-volume-to-sink-3d-realization/).
