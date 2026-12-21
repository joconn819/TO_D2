# Physical volume bounds

Generated rectangular and box cases accept
`{"type":"volume","upper_bound":0.6}` and
`{"type":"volume_fraction","upper_bound":0.35}` in `constraints`.
The physical bound uses the case mesh length squared in 2D and cubed in 3D.
The tightest bound, including `optimization.volume_fraction`, is applied through
the existing volume inequality. Each type may appear once. Bounds must be
positive and finite, and fraction bounds cannot exceed one.

Successful generated-domain runs write `<name>.volumes.json` with the domain
measure, material measure, fraction and each explicit constraint's signed
residual. A nonpositive residual satisfies the upper bound. For regional cases, `volume` and `volume_fraction` refer to design material and
the design-domain measure. `total_volume` and `total_volume_fraction` include
fixed solids and use the entire domain as the fraction denominator. Keep-out
material at the numerical density floor is reported separately and excluded
from total material. A total budget below the fixed-solid volume is rejected.
The bounded 3D L-bracket stress pilot also accepts these bounds. Its
1×1×0.2 envelope contains a notch, leaving 0.128 cubic units of design
domain. The missing notch has no density variables or material contribution.
The pilot reports bounds in `volumes.json`. Independent Q1 reanalysis and
cell integration agree on Serial and CUDA after two updates. The final
material volume is 0.0446991 against a bound of 0.0448.

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_bracket_volume_bounds_3d.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/bracket-volume
```

Repeat with `--backend cuda` and the CUDA executable. These pilots establish
integration only. General imported domains remain outside this slice.

Structured Gmsh heat and 2D L-bracket bounds use the active domain measure.
Missing heat cells are excluded from physical volume and reported separately
as outside-domain volume and numerical-floor contribution. General imported
domains remain unsupported.

Three-update Q1 pilots on Serial and CUDA check a 2×1 elasticity domain with
a physical bound of 0.6 and a unit 3D heat domain with a physical bound of
0.32. Independent integration of the exported cell densities agrees with
the reported material measure within 8.4e-9. Both cases also declare a
fraction bound of 0.35. These are wiring checks and do not establish convergence.

Reproduce with the configured executables, adjusting their output directory
to match the CMake cache.

```bash
build/reference-venv/bin/python benchmarks/check_volume_bounds.py \
  --backend serial --executable build/repo-serial/projection-bin/topd2 \
  --output /tmp/volume-serial
build/reference-venv/bin/python benchmarks/check_volume_bounds.py \
  --backend cuda --executable build/repo-cuda/projection-bin/topd2 \
  --output /tmp/volume-cuda
```

Regional 2D elasticity and 3D heat pilots also check fixed solids and keep-outs
against independent VTU integration on Serial and CUDA. Maximum measure error
is 1.4e-9. Reproduce with `benchmarks/check_regional_volume_bounds.py` using
the same arguments as the checker above.

The 20×20 bracket has 256 active cells and area 0.64. The independent
active-density integral agrees within 2e-16 on Serial and CUDA. Structured
Gmsh heat checks cover role maps, refinement and a notched domain with 0.36
outside the physical domain. Reproduce with
`benchmarks/check_bracket_volume_bounds.py` and
`benchmarks/check_gmsh_heat_volume_bounds.py` using the arguments above.
