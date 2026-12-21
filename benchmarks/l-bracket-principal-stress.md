# Principal stresses on fixed bracket solids

Independent Q1 sharp-solid reanalysis now reports signed maximum and minimum
principal stresses at Gauss points. The 2D plane-stress tensor includes a
zero out-of-plane principal stress. The 3D tensor uses all six symmetric
stress components. Eigenvalues are sorted at each sample. Regional extrema
use the same physical exclusion regions as the von Mises refinement study.

| Solid | Subdivision | Regional minimum | Regional maximum |
|---|---:|---:|---:|
| 2D, MPa | 1 | −8.252 | 9.034 |
| 2D, MPa | 2 | −9.891 | 9.457 |
| 2D, MPa | 3 | −12.091 | 11.472 |
| 3D, unit load | 1 | −147.646 | 163.805 |
| 3D, unit load | 2 | −211.147 | 171.845 |
| 3D, unit load | 3 | −256.542 | 213.894 |

Both signed extrema continue to grow in magnitude on the last refinement.
These samples do not establish a continuous principal-stress bound.
The 2D and 3D loads and materials differ. The measurements are reported
metrics on fixed solids. The [3D optimization pilots](l-bracket-principal-optimization.md)
and [2D optimization pilot](l-bracket-principal-2d.md) now exercise
principal-stress adjoints.

The reference checks cover uniaxial tension and compression, pure shear,
hydrostatic pressure, and the von Mises invariant. All six reanalyses match
the archived regional RMS von Mises measurements and pass equilibrium.
Each run used a 4 GiB address-space cap and a 180-second timeout. Maximum
recorded RSS was approximately 625 MiB.

Run `OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_bracket_principal_stress.py`
to verify the [archived results](../docs/assets/data/l-bracket-principal-stress-20261221/).
The [2D](l-bracket-regional-solid-refinement.md) and
[3D](l-bracket-solid-refinement.md) reports give the source geometry and
reproduction commands.
