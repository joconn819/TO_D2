# Centered patch refinement pilot

The adaptive patch policy solves a local correction problem on the uniformly
subdivided Q1 patch surrounding each coarse cell. The patch includes one
coarse-cell halo in every direction. Artificial patch boundaries have zero
correction, physical clamps or sinks remain fixed, and physical loads are
included. The score is the correction energy inside the central parent.
The highest-scoring quarter of parents in 2D and eighth in 3D are subdivided once.
The pilot supports the standard left-clamped or left-sink cases only and
limits the coarse grid to 512 cells.

An independent SciPy Q1 calculation compares the scores against the
energy of the uniform fine-space correction on 16 frozen designs.
The centered score captures more of the parent energy than the existing
weighted flux-jump score in 15 fields and ties on one. Capture ranges
from 0.513 to 0.929 in 2D and 0.319 to 0.755 in 3D. Each whole-patch
correction energy is bounded by the global fine-space error in these
checks. Overlapping patch energies cannot be summed as an error lower bound
without accounting for overlap.

The [nested results](../docs/assets/data/local-patch-indicator-20261224/nested.json)
and [Serial comparison](../docs/assets/data/local-patch-indicator-20261224/native-serial.json)
and [CUDA comparison](../docs/assets/data/local-patch-indicator-20261224/native-cuda.json)
record the individual fields. Four native selections agree with the
independent scores on seeded heat and elasticity fields in both dimensions.
The largest coarse compliance relative difference is 3.11e−13.
Directional differences also pass with unchanged selections. All four
case-runner checkpoint replays pass in both builds.

Four six-update optimized fields also favor centered patches at the native
selection fractions. The 2D/3D heat captures are 0.459/0.233 versus
0.385/0.193 for jumps. Elasticity captures are 0.538/0.447 versus
0.471/0.173. The [optimized-field archive](../docs/assets/data/local-patch-indicator-20261224/optimized.json)
includes the designs and timings. These are separate bounded runs and
provide no convergence evidence.

The local solves cost more than flux jumps. The study does not establish a
general estimator bound, convergence of adaptive optimization, or behavior
for arbitrary boundary conditions. Design sensitivities are evaluated on
the selected mesh for each solve. Selection can change discontinuously as
the design changes.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build/reference-venv/bin/python benchmarks/patch_indicator_reference.py --output /tmp/nested.json
build/reference-venv/bin/python benchmarks/check_native_patch_indicator.py --executable BUILD/topd2 --output /tmp/native.json
build/reference-venv/bin/python benchmarks/optimized_patch_indicator.py --executable BUILD/topd2 --output /tmp/optimized.json
ctest --test-dir BUILD -R adaptive_patch_case --output-on-failure --parallel 1
```
