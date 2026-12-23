# Portable scale protocol

For the December 16 single node sweep, the host is an AMD Ryzen 7 7435HS
(16 logical CPUs); the device is an NVIDIA GeForce RTX 4060 Laptop GPU
(8,188 MiB reported, driver 595.112.07). Runs use one host thread.
The host RSS cap is 4 GiB and sampled device memory cap is 6 GiB. A pilot
has a 600 s cap; a 20-update run has a 3,600 s cap. A full run requires
matching successful pilots whose measured time multiplied by 20 is at
most 3,600 s. A full run whose matching pilot fails that projection is a
protocol-limited stop, not a solver-quality failure; the recorded cases are
production 2D 512×256 elasticity (6067 s projected, 5927 s after the
energy-update pilot) and the December 20 high-cost elasticity pilots
(568.64 s 2D and 183.47 s 3D on Serial, above the 180 s threshold). Do not
rerun them under this protocol without an explicit budget decision.
The objective parity tolerance is 1e−4 relative, the true
state residual gate is 1e−10, and the volume bound is 0.4.

The default stack uses identity density mapping, SIMP and Jacobi. The
high-cost stack uses a radial filter, robust projection and SIMP
continuation, phase-field regularization and MMA. Field output is selected
explicitly with `--export-fields`; pilot and full settings must match.
The high-cost field checker verifies ordering and the dilated volume.
Scale runs are fixed-budget probes. Timings that overlap builds or other
runs are identified in the results and cannot establish isolated speedup.
The device sampler may miss short peaks.

Use `tools/run_portable_scale_suite.py` with the Serial and CUDA binary
directories, `--stack high-cost --export-fields`, and a new output directory.
Select individual physics and dimensions with repeated `--case` flags.
For the local CUDA 13.3 build, set
`LD_LIBRARY_PATH=/home/justin/.local/cuda-13.3/lib64:${LD_LIBRARY_PATH:-}`
when launching the executables from a clean shell. The toolkit root is
recorded as `CUDAToolkit_ROOT` in the CUDA build's `CMakeCache.txt`.
