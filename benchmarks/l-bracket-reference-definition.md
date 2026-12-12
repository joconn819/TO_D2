# L-bracket benchmark reference definition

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
| Applied load | Downward resultant 200 kN over a 0.05 m segment at the free end of the horizontal leg, as drawn in Figure 18 |
| Material | Plane stress, Young's modulus 70 GPa, Poisson ratio 0.25 |
| Objective and constraint | Minimize compliance with 40% volume fraction over the L-shaped active domain |
| SIMP filter reference | Density filter radius 0.036 m |
| Mesh ladder | 40×40, 80×80, and 160×160 cells over the 1 m square background, with notch cells omitted |

The source reports filtered SIMP runs on these three grids. Its tabulated
compliances and iteration counts are tied to its finite-volume discretization
and implementation. Do not use those values as direct deal.II acceptance
targets. Before freezing the force units and exact boundary segment in an
executable case, cross-check `L_bracket.m` against the paper's figure and
stated resultant.

## TO_D2 classification and acceptance sequence

The planned implementation is a **literature-based finite-element
adaptation**, not a reproduction: the source uses finite-volume theory, while
TO_D2 uses deal.II finite elements. Preserve the geometry, boundary/load
definition, plane-stress law, SIMP, physical filter radius, and volume fraction
where their conventions can be mapped. Report the discretization difference
and compare topology and responses without claiming numerical identity.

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
gates pass.
