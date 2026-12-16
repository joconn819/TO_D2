# Portable scale residual failure

Source revision: ab826cc4d01007b4ba6efa80ca9bd6ef74a44b53.
The 512×256 heat pilot completed two states on both backends but returned
failure: recomputed residuals reached 3.49e-10, above the declared 1e-10
gate. The recursive CG tolerance was 1e-12. The suite was paused after
these failures; no 20-update run or other pilot was started. The records
include executable hashes, timing, host RSS and sampled CUDA memory.

The subsequent implementation adds bounded residual restarts and must
pass the same gate before any longer run.
