# Production portable operator profiling

An optional Kokkos tool records explicit CUDA host/device copies and elapsed
host time inside the production operator's setup, coefficient, solve and
energy regions. The tool also reports copies outside those regions. It
measures Kokkos-reported copies only and excludes scalar fills, implicit
runtime transfers, and scalar reductions. Region times include tool overhead
and host dispatch. Asynchronous work can complete after a region ends, so
these figures are not GPU kernel timings.

## Results

The four two-update cases ran on the RTX 4060 Laptop GPU. Before the change,
the heat solve regions copied 19,992 bytes (2D) and 7,560 bytes (3D) back to
the host. Compliance-only heat optimization now retains the solved state
on the execution space and evaluates compliance there. Both solve regions
record zero device-to-host bytes afterward. Coefficients and cell energies
still cross the boundary, and other optimization work remains on the host.

| Case | Setup calls | Solve calls | Solve D2H before | Solve D2H after |
| --- | ---: | ---: | ---: | ---: |
| 2D heat | 3 | 3 | 19,992 B | 0 B |
| 3D heat | 3 | 3 | 7,560 B | 0 B |
| 2D bracket | 1 | 6 | 28,512 B | unchanged |
| 3D bracket | 3 | 6 | 128,304 B | unchanged |

Stress and temperature responses still require host states. The 2D bracket
reuses its operator setup across evaluations. The production 3D bracket
optimization also reuses one operator now (`setup.calls == 1`; the archived
three-setup profile predates commit `098cccbe`). Heat paths still rebuild setup
for each evaluation. Host-region times and all observed copy counts are in
the archived JSON files. The Serial Kokkos build has dynamic tools disabled,
so transfer profiling was performed on CUDA.

Serial/CUDA case parity passes after the heat change. Maximum design gaps
are 1.07e−14 and 1.28e−15 for 2D and 3D. Temperature response optimization
also matches the host operator on both backends within 1.53e−15 relative
objective and 4.45e−16 absolute design difference.

## Reproduce

Build both app targets with the repository's serialized instructions. Compile
the tool against the installed Kokkos headers and run a CUDA case.

```sh
c++ -std=c++17 -O2 -shared -fPIC -I build/kokkos-cuda-install/include \
  tools/portable_case_profile.cc -o build/portable_case_profile.so
export KOKKOS_TOOLS_LIBS="$PWD/build/portable_case_profile.so"
export TO_D2_PORTABLE_PROFILE="$PWD/build/heat-profile.json"
export LD_LIBRARY_PATH="$HOME/.local/cuda-13.3/lib64:${LD_LIBRARY_PATH:-}"
python3 tools/topd2.py run cases/heat-l-shaped-portable-32x32.json \
  --executable build/repo-cuda/projection-bin/topd2 --backend cuda --output-dir build/profile-heat
python3 tools/check_portable_case_profile.py build/heat-profile.json --physics heat --require-resident
unset KOKKOS_TOOLS_LIBS TO_D2_PORTABLE_PROFILE
python3 tests/check_portable_heat_responses.py \
  --executable build/repo-cuda/projection-bin/topd2 --backend cuda
```

[Raw profiles and parity results](../docs/assets/data/portable-production-profile-20261220/)
retain the measured copy counts. Larger meshes, setup reuse and GPU kernel
timings remain open.

The current 3D bracket retains its operator. The [reused profile](../docs/assets/data/bracket-repeatability-20261223/reused-profile.json) records one setup and six solves. Check it with `--setup-calls 1`.
