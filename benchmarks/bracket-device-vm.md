# Portable von Mises response

The 3D portable bracket evaluates von Mises samples and assembles the
weighted state derivative on the execution space. The adjoint solve
uses that device RHS. The host still selects the sampling region and
computes KS weights. Principal-stress responses retain host sampling.
The direct density partial and the cross-energy contraction are unchanged.

Serial and CUDA bracket stress, principal stress and optimization tests
pass. The 40-update CUDA run passes independent reassembly with sampled
peak 173.24189 against 174.23949. The quadrature integration used for
the adjoint divides by JxW because the KS response sums point samples
without quadrature weights.

The [two-update profile](../docs/assets/data/bracket-vm-20261224/profile.json)
records zero solve D2H bytes. It also records 98,304 bytes in each direction
outside named regions, corresponding to sample and weight arrays. This
exceeds the previous 64,152-byte state readback. Total measured D2H is
122,880 bytes including energy and cross-energy. A device KS reduction
with a resident sampling mask and weights is needed to reduce traffic.
The profiler excludes scalar copies and implicit runtime transfers.

The [independent audit](../docs/assets/data/bracket-vm-20261224/audit.json)
records the final checks. Reproduce with a two-update portable bracket
case and the profiling tool described in [the profiling guide](portable-production-profile.md).
