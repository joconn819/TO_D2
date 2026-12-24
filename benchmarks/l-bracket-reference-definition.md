# L-bracket benchmark reference definition

## Separate unit-load stress study

The stress studies use the same true-notch shape with unit load and unit
Young's modulus. The 3D extrusion is 0.2 thick. The stress sampling region
excludes y ≥ 0.9 and disks of radius 0.1 about (0.4, 0.4) and (0.975, 0.4).
These exclusions extend through the full 3D thickness. The remaining
physical area is 0.5661103649 and the 3D volume is 0.1132220730.
The Q1 Gauss-point counts are 904, 3,616, 14,484 and 57,967 for
20² through 160². The 20×20×2 and 40×40×4 counts are 3,616 and 28,928.
Independent geometric integration and archived-count checks are in
[the sampling audit](../docs/assets/data/bracket-sampling-20261224/geometry.json).
Run `python3 benchmarks/check_bracket_sampling_geometry.py` to repeat it.
These sampled regions exclude the corner itself and do not bound the
continuous stress field. See [the stress definition](l-bracket-stress-reference.md).

## Selected source

Use the L-bracket case in Araujo et al., [TOP2DFVT: An Efficient Matlab
Implementation for Topology Optimization based on the Finite-Volume
Theory](https://doi.org/10.12688/f1000research.150945.2), section 6.3 and
Figure 18. The paper defines compliance minimization for plane-stress
elasticity with SIMP and RAMP variants. Its companion [archived MATLAB
source](https://doi.org/10.5281/zenodo.11391501) includes `L_bracket.m`.

## Published case data

| Input | Definition |
|---|---|
| Outer geometry | 1.0 m × 1.0 m square |
| Removed notch | Upper-right 0.6 m × 0.6 m square, leaving 0.4 m wide legs; active area 0.64 m² |
| Support | Fixed top boundary of the vertical leg |
| Applied load | Downward load on a 0.05 m segment near the right end of the horizontal leg's inner notch boundary; Figure 18 labels the load intensity as `P/d`, with `P=200 kN` |
| Material | Plane stress, Young's modulus 70 GPa, Poisson ratio 0.25 |
| Objective and constraint | Minimize compliance with 40% volume fraction over the L-shaped active domain |
| SIMP filter reference | Density filter radius 0.036 m |
| Mesh ladder | 40×40, 80×80, and 160×160 grids over the 1 m square reference domain |

The companion [archived MATLAB source package](https://zenodo.org/records/11391501)
is useful for resolving the support and load location, but it is not a faithful
executable specification of the paper. `L_bracket.m` creates an inclusive
point grid and marks upper-right design variables as zero; its core treats
`nx,ny` as cell counts, leaving a point-to-cell indexing offset. The core
assembles every cell with an `Emin=1e-9 E0` ersatz stiffness, so the notch is
not actually removed. It assigns `P=-200` to every selected load degree of
freedom instead of normalizing the group to the paper's stated total `P`, and
the archived helper defaults to `nu=0.3` and RAMP. The paper reports
`nu=0.25` and has a SIMP density-filter variant. Its source filter uses an
integer neighbor count, which is close to a 0.036 m radius on the 40×40 grid
but changes physical radius with resolution. These differences mean the
archive's compliance, topology, and iteration tables are not direct deal.II
acceptance targets.

## TO_D2 classification and acceptance sequence

The planned implementation is a **literature-based finite-element
adaptation**, not a reproduction: the paper uses finite-volume theory, while
TO_D2 uses deal.II finite elements, and its archived helper differs from the
paper in the ways listed above. Follow the paper's plane-stress law, SIMP
density-filter variant, 0.036 m physical filter radius, active-domain volume
fraction, and figure-defined support/load setup. Normalize the applied load to
the stated total resultant and document the selected segment explicitly.
Report the discretization and setup differences without claiming numerical
identity.

## Current mesh/import smoke

`tools/generate_l_bracket_mesh.py` creates the grid-aligned 20×20 MSH 2.2
fixture at `cases/meshes/l-bracket-20x20.msh`. It omits the upper-right cells
from the element list, tags the top support and a single 0.05 m inner-edge load
segment, and produces 256 quadrilaterals with area 0.64 m². The generic mesh
inspector finds all named groups and reports that area. The fixed-density Gmsh
elasticity path now selects `plane_strain` (the default) or `plane_stress`. On
this mesh the plane-strain control returns 594 Q1 displacement DoFs, compliance
58.2396033651, integrated vertical load −200,000 in the 2D per-thickness
convention, and relative solve residual 3.77e−13. The plane-stress path returns
the same DoFs and load, compliance 62.2654672176, and residual 3.74e−13. The
focused CUDA-configured C++ target and the compiled application's Python-runner
CLI both pass for plane stress after serial builds with `CUDA_ROOT` unset and
NVCC absent from the incoming `PATH`; the model target is under a 4 GiB cap and
the end-to-end solve under 1 GiB.

This is a geometry/import/resultant smoke, not the planned optimization case.
It has no density variables, active-cell filter, or optimization volume
constraint. Those gaps remain for the next implementation slice.

The notch must be absent from the analysis mesh. A minimum-density region is
not equivalent to the removed domain: it leaves elements, stiffness, and
filter neighbors in the notch. The first implementation gate is a small
grid-aligned 2D case with exact active area, named clamp/load groups, exact
integrated load, free residual and reaction checks, volume over active cells,
and a directional derivative through the active-cell density filter. Add
Serial/CUDA-design parity at one or two updates before starting the 40×40
reference run. Then use 80×80 and 160×160 for fixed-physical-filter response
and topology sensitivity evidence, subject to measured memory and runtime.

General imported unstructured elasticity optimization, stress-constrained
formulations, and the later mesh ladder remain unsupported until their own
gates pass. The fixed-density Gmsh reference now supports plane stress while
retaining plane strain as the default; active-cell filtering, optimization,
and active-domain volume accounting are still unimplemented for L-brackets.
