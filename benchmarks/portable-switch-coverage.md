# Portable scientific switch coverage

`tools/portable_switch_coverage.py` derives a deterministic pairwise screen
from the scientific axes in `tools/c3_manifest_coverage.py`: optimizer,
density mapping, material law and continuation, and regularization. Each
selected configuration runs heat and elasticity in 2D and 3D on Serial and
CUDA with the portable Q1 fixtures. The fixture checks its assembled reference,
centered derivatives, residual and volume, and the runner compares backend
objective histories. Robust exports also pass field ordering and volume checks.

The screen records flags, executable hashes, run records, parity results and
field hashes in its summary. It discards temporary field files after checking
them. It covers pairs of the four scientific axes, not every higher-order
combination. The high-cost scale stack is tested separately.

This is a screen of the standalone unit boxes. Production geometry, multiple
loads and constraints, alternate solvers and storage, checkpoints, realization,
and the rest of the Stage 2 switch manifest still require integration and
qualification. Transfer callbacks cover explicit Kokkos copies only.

Reproduce after building the two portable targets in both build trees:

```sh
LD_LIBRARY_PATH="$CUDA_ROOT/lib64" python3 tools/portable_switch_coverage.py \
  --serial-dir build/repo-serial/projection-bin \
  --cuda-dir build/repo-cuda/projection-bin --output OUTPUT_DIRECTORY
```

The runner caps the whole screen at 1,800 seconds and each fixture at
120 seconds, with 4 GiB host RSS and 6 GiB sampled device limits.

## December 16 results

The [42-screen archive](../docs/assets/data/portable-switch-screen-20261216/)
covers every scientific pair in the four axes. All 336 exported fields were
fingerprinted, including 96 robust fields checked for ordering and volume.
The maximum backend objective gap at logged precision was zero; the largest
centered gradient gap was 1.86e−12 and the largest state residual was
1.10e−12. These are small fixture results, not production switch qualification.
