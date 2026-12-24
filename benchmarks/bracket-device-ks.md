# Device von Mises KS reduction

The portable 3D bracket now reduces the von Mises maximum and exponential
sum on the execution space. The resulting weights stay there for adjoint
assembly. The host supplies a geometry mask, cached across evaluations,
and receives the scalar response and weighted cell values for the direct
material derivative. Principal stresses still use the host response path.

The [CUDA profile](../docs/assets/data/bracket-ks-20261224/profile.json)
covers two updates on 20×20×2. It records 36,864 bytes D2H across energy,
cross-energy and stress KS, plus 32,768 bytes H2D for the mask once.
The previous host-weighted device response transferred 122,880 bytes D2H
and 98,304 bytes H2D outside the named solve regions. Scalar reductions
and implicit runtime transfers are excluded by the profiler.

Both builds pass the stress, principal-stress and optimization CTests.
The 40-update CUDA run passes independent final reassembly, with sampled
peak 173.20651 against 174.23949. Reduction order can change the
optimization trajectory. The [audit](../docs/assets/data/bracket-ks-20261224/audit.json)
records the final checks.

Verify the archived profile with

```sh
python3 tools/check_portable_case_profile.py \
  docs/assets/data/bracket-ks-20261224/profile.json \
  --physics elasticity --require-resident --require-stress-ks --setup-calls 1
```

The [run archive](../docs/assets/data/bracket-ks-20261224/optimization.tar.gz)
contains the 40-update histories and fields. The profile case is recorded
separately in the same directory. The release-evidence manifest includes
the report and these artifacts.
