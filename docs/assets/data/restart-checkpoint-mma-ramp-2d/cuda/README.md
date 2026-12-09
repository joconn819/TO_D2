# CUDA checkpoint recovery artifacts

These files are the archived output of `tests/test_restart_checkpoint.py` on the CUDA backend. The interrupted process was terminated after update 5, and the saved state resumed to update 20. The uninterrupted and resumed folders contain the comparable run summaries, density, objective history, and linear-solve traces. `mismatch/` records rejection of a changed physical width before solve output. The scale-runner manifests and outputs cover both fresh and resumed executions.
