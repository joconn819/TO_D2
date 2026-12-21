# Regional volume accounting

Successful regional case runs write a `.volumes.json` file alongside the
optimization summary. The design domain and fixed-solid and keep-out volumes
are geometric measures in the case mesh units. Design material is the
reported physical design fraction multiplied by design-domain volume.
Total material adds fixed solid to design material. The keep-out density
floor is reported separately as an ersatz density volume and is excluded
from total material.

The generated 2D and 3D elasticity cases run on Serial and CUDA. The 2D
case has design domain 1.625, design material 0.65, fixed solid 0.25 and
keep-out 0.125 in squared mesh units. Total material is 0.9. The 3D case
has total domain 2 and total material 0.988889 in cubed mesh units.
See the [outputs](../docs/assets/data/regional-volumes-20261221/).
