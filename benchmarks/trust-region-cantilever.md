# Smooth cantilever optimizer comparison

A standalone SciPy reference compares SLSQP and trust-constr on 8×4 and
16×8 generated plane-strain cantilevers. Both use the same two-field
density filter, SIMP compliance, bounds and one physical-volume inequality.
The objective is scaled by initial compliance. This pilot uses Serial
NumPy/SciPy. The case runner exposes both methods through a bounded
reference adapter. It has no native CUDA implementation.

Trust-constr uses an exact reduced Hessian. Its directional product is
checked against central differences of the design gradient. The largest
relative difference is 9.1e−8. Projected stationarity is measured using
a fitted nonnegative volume multiplier and bound projection.

| Grid | Method | Iterations | Compliance | Projected stationarity |
|---|---|---:|---:|---:|
| 8×4 | SLSQP | 42 | 9.48777 | 7.2e−7 |
| 8×4 | trust-constr | 58 | 9.44605 | 3.8e−7 |
| 16×8 | SLSQP | 197 | 9.42012 | 1.8e−8 |
| 16×8 | trust-constr | 62 | 9.40962 | 1.2e−5 |

All final volume fractions are 0.4 within 1e−8. Both methods pass the
projected stationarity gate of 3e−5 and the complementarity gate of 3e−5.
The objectives differ by up to 0.45%, consistent with distinct local
solutions of the nonconvex SIMP problem.

An earlier BFGS run missed the projected stationarity gate on 16×8.
A low initial barrier also failed the gate. The final runs use the
directionally checked exact Hessian and feasible bounds. The iteration
cap remains 300 and the wall-time cap is 180 seconds per run.

Run `build/reference-venv/bin/python benchmarks/trust_region_cantilever.py
--nx 16 --method trust-constr` on one line with BLAS threads set to one.
[Measured results](../docs/assets/data/trust-region-cantilever-20261221/)
are archived.

## Case runner

Use the reference Python environment to validate or run
`cases/elasticity-slsqp-pilot.json` and
`cases/elasticity-trust-constr-pilot.json`. The adapter supports 8×4 and
16×8 meshes with fixed geometry, load, material, filter and volume settings.
It writes design and physical density CSVs, an iteration history and a
qualification summary. The 16×8 case-runner outputs pass an independent
Q1 reanalysis. See the [pilot outputs](../docs/assets/data/trust-region-pilot-20261221/).

```bash
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python tools/topd2.py run   cases/elasticity-trust-constr-pilot.json --output-dir /tmp/trust-pilot
```

The pilot rejects CUDA, checkpoint and realization
options. It does not extend the native optimizer registry.

## Thermal compliance extension

The [SLSQP](../cases/heat-slsqp-pilot.json) and
[trust-constr](../cases/heat-trust-constr-pilot.json) heat pilots use
a 2×1 rectangle, a full left sink at zero temperature, uniform source
1 and right-edge inward flux 0.5. Conductivity is 0.001 + 0.999ρ³.
The filter radius is 0.35 and the physical volume limit is 40%.
The scalar Q1 state uses tensor-product element matrices. The reduced
Hessian uses the same compliance derivative as elasticity with one
unknown per node. A separate quadrature assembly checks all exports.

| Grid | Method | Updates | Thermal compliance | Projected stationarity |
|---|---|---:|---:|---:|
| 8×4 | SLSQP | 48 | 38.99505 | 6.85e−7 |
| 8×4 | trust-constr | 56 | 31.94303 | 1.08e−6 |
| 16×8 | SLSQP | 174 | 40.93747 | 1.67e−7 |
| 16×8 | trust-constr | 112 | 42.31568 | 1.10e−5 |

The ranking reverses with refinement. Both methods meet the existing
local stationarity criteria. The largest heat Hessian directional error
is 2.02e−8. Independent thermal compliance agrees to 3.87e−15 relative.
This comparison uses bounded Serial SciPy references only.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 tools/topd2.py run cases/heat-trust-constr-pilot.json --output-dir /tmp/thermal
python3 benchmarks/check_trust_region_pilot.py /tmp/thermal/heat-trust-constr-pilot
```

[All eight inputs, histories, designs and reports](../docs/assets/data/classical-nand-20261223/runs.tar.gz)

## Matched native MMA controls

Extract the eight-run archive into a directory and pass it to
`python3 benchmarks/check_classical_mma.py DIRECTORY` with the built
Serial executable. The [comparison](../docs/assets/data/classical-nand-20261223/comparison.json)
uses identical geometry, filter, SIMP, load, initial density and volume
limit. Native MMA uses a 0.2 move limit and 300 updates. The SciPy
methods stop under their own tolerances. Initial compliance matches
within 1e−9 relative and the largest native exported-field reassembly
error is 1.66e−8. At 8×4 and 16×8 the native thermal responses are
32.67483 and 33.48488. Mechanical responses are 9.45148 and 9.41324.
MMA reaches the cap in all four runs. The results support comparison
of final designs only, without a common stationarity or work budget.

## Compiled Serial state and gradient

Supply `--executable build/repo-serial/projection-bin/topd2` to the case
runner to retain a compiled process across evaluations. SciPy supplies
the outer optimizer. The compiled solver evaluates filtered compliance
and its raw-design derivative. Trust-constr uses the independent reduced
Hessian. Omitting the executable retains the original reference settings.

The original barrier parameter 0.01 and gtol 1e−9 yielded SciPy success
on 16×8 heat but projected stationarity 1.0004e−4. Tightening gtol alone
to 1e−11 still missed the gate and 1e−13 exhausted 300 iterations.
All compiled trust-constr pilots therefore use the SciPy starting
barrier 0.1 and gtol 1e−11. The external 3e−5 and 300-update gates
are unchanged. This changes the optimization trajectory. On 16×8 heat
the compiled run reached 33.48145 versus 41.43890 in the initial
failed trial. These local solutions cannot establish a solver ranking.

[Eight audits](../docs/assets/data/native-classical-20261223/comparison.json)
and [inputs, histories and designs](../docs/assets/data/native-classical-20261223/runs.tar.gz)
cover both grids and physics. Errors against independent compliance
and gradients at uniform, ramp and final designs stay below 6.15e−13.
Independent final compliance gaps stay below 1.03e−13. Both builds
exercise Serial. Reproduce under the single-thread 4 GiB environment.

```sh
for b in serial cuda; do
  build/reference-venv/bin/python benchmarks/check_native_classical.py \
    build/repo-$b/projection-bin/topd2 /tmp/classical-$b
done
python3 - <<'CHECK'
import json
a,b = [json.load(open(f"/tmp/classical-{k}/comparison.json")) for k in ("serial","cuda")]
assert a.keys() == b.keys() and len(a) == 8
assert max(abs(b[k]["compliance"]/a[k]["compliance"]-1) for k in a) < 1e-6
CHECK
```
