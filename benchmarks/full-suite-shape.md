# Full verification after native shape sequences

Revision `2ec05ed1913781b04136df12e951b9f900a3d05c` passed serialized
Release builds under the 4 GiB address-space cap. All 311 Serial tests
passed in 317.54 s. All 545 CUDA-build tests passed in 549.06 s.

[Complete build and test logs](../docs/assets/data/full-suite-shape-20261224/)
include the native nodal and area-sequence checks. The CUDA-build suite
includes Serial and CUDA-design tests. The commands and environment match
the [previous full verification](full-suite-bracket-nodal.md).
