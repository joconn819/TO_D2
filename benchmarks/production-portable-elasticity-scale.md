# Production portable elasticity scale

The 64×32×32 cantilever passed paired 20-update runs on Serial and CUDA.
Both runs completed 21 states with volume 0.4 and true residual below 1e−8.
The maximum relative compliance gap was 8.25e−13. The maximum exported
Float32 physical-density gap was 5.97e−8.

| Backend | Wall seconds | Peak host MiB | Sampled device MiB |
| --- | ---: | ---: | ---: |
| Serial | 1042.74 | 651.0 | — |
| CUDA | 176.17 | 854.1 | 500.0 |

The runs overlapped other work. These times do not establish isolated
speedup. The device sampler may miss brief peaks. Both runs used the
production operator at revision `dab65609` or its identical precommit
source, and executable hashes are recorded in the archive.

## 512×256 limit

The original Serial pilot hit its 1,500 CG iteration cap. A separate
3,000-iteration diagnostic passed in 303.37 s on Serial and 120.93 s on CUDA.
The Serial pilot projects to 6067 s for 20 updates, exceeding the 3600 s
full-run gate. The paired full run was skipped. The pilot comparison passed
at 7.67e−13 relative compliance and 2.99e−8 exported density gap.
The first diagnostic and the successful pilots remain archived.

The protocol caps pilots at 600 s, full runs at 3600 s, host RSS at 4 GiB
and sampled device memory at 6 GiB. The full-run gate requires a successful
matching pilot with its elapsed time multiplied by 20 at most 3600 s.
A fixed-budget result does not establish design convergence.

## Protocol-limited stops

Under the [scale protocol](portable-scale-protocol.md) two elasticity cells
cannot be run as matched full pairs. This is a time/eligibility limit, not a
solver-quality failure:

- Production 2D 512×256 elasticity: the original 1,500-iteration CG pilot
  failed its residual gate; the 3,000-iteration diagnostic passed with
  Serial at 303.37 s (projected 6067 s for 20 updates), and the
  execution-space energy pilot took 296.36 s (projected 5927 s). Both exceed
  the 3600 s full-run gate, so the full pair was skipped under the protocol.
- December 20 high-cost elasticity pilots: Serial took 568.64 s in 2D and
  183.47 s in 3D, above the 180 s pilot eligibility threshold. Both full
  pairs were skipped. CUDA pilots passed (214.91 s and 36.49 s).

Rerunning either pair requires an explicit budget decision (a raised
full-run gate or a CUDA-only pilot); until then, they remain protocol-limited.
A fixed-budget result does not establish design convergence.

## Execution-space energy update

The 2D compliance-only path now evaluates unit cell energies and state work on
the execution space. Stress and displacement responses retain the host path.
Fresh 512×256 pilots passed with a 3,000-iteration CG cap. Serial took
296.36 s and CUDA took 119.80 s. Their maximum relative compliance gap was
7.65e−13 and their exported physical-density gap was 2.98e−8. The Serial
projection is 5927 s, so the full pair remains ineligible. Timing includes
case setup and output and does not isolate the energy kernel speedup.

The [pilot archive](../docs/assets/data/portable-elasticity-energy-20261220/)
also records nonunit-modulus reference checks and the 12 production switch
stacks on both backends. Generated 2D cases reject plane stress until their
operator implements it. Supported Gmsh cases retain plane-stress selection.

## Reproduce

```sh
python3 tools/run_portable_case_scale.py --physics elasticity --dimension 3 \
  --backend serial --updates 1 --executable build/repo-serial/projection-bin/topd2 \
  --output build/elasticity3-pilot
python3 tools/run_portable_case_scale.py --physics elasticity --dimension 3 \
  --backend serial --updates 20 --executable build/repo-serial/projection-bin/topd2 \
  --pilot build/elasticity3-pilot/execution.json --output build/elasticity3-serial
```

Repeat for CUDA with the CUDA executable and compare the full directories
using `tools/compare_portable_case_scale.py`. The [archive](../docs/assets/data/production-portable-elasticity-scale-20261220/)
includes case files, histories, solver traces, execution records and compressed
3D density VTUs. The comparator reads physical density from Float32 VTUs.
