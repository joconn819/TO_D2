# Elasticity scale pilots

The 512×256 Serial pilot printed a true residual of 1.20186174524e−10
against the 1e−10 gate after its bounded restarts. The process was
terminated immediately (exit 143) before its second state. Its execution
record therefore has no automatic stop reason. The CUDA pilot passed
both states, but the paired 20-update run was skipped.

Both 64×32×32 pilots passed and their objectives matched. The Serial
pilot took 194.32 s, projecting 3886 s for 20 updates, beyond the
3600 s full-run budget. The full pair was skipped. Runs overlapped
other work; timings are not isolated measurements.

All binaries were built from revision `cf3b12e`; hashes and resource
records are in each execution record.
