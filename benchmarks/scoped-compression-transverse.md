# Separate compression and transverse constraints

The [2D cantilever case](../cases/elasticity-compression-transverse-scoped-2d.json)
uses a left clamp and two independent right-edge traction states. Compression
has vector (-1, 0) and transverse loading has vector (0, -1). Both act on
the middle half of the edge. The objective is compression compliance.
The regional KS von Mises bound selects `compression`, and the tip
displacement-magnitude bound selects `transverse`. Each constraint has its
own bound, scale and total design sensitivity. The loads are never
superposed. The shared density is updated using both inequalities and the
volume limit.

## Input

Set `load.aggregation` to `single` and `load.objective_case` to the
objective's load name. Omit weights from every load and specify `load_case`
on every response constraint. The runner supplies normalized compatibility
values to the native interface, which ignores them for named responses.
For multiple loads, each response constraint must explicitly specify
`load_case` or `load_aggregation`. The objective's aggregation never
implicitly selects the constraint aggregation. Use `load_case` for an
independent inequality. Weighted and worst-case constraints require an
explicit `load_aggregation` and remain available for intentional use.
For single-objective runs, the result lists `objective_selected` for each load
and omits compatibility weights. Existing explicitly weighted cases remain supported. A weighted or worst-case
response requires the existing weighted input format.

This implementation supports named constraints for generated 2D assembled
plane-strain NAND cantilevers with MMA. It permits one displacement constraint
and one von Mises constraint. The example samples stress at cell centers in
the normalized interior box [0.25, 0.75] × [0.25, 0.75]. The bound covers
that sampled region only. The model uses linear elasticity and does not
assess compression buckling.

## Related literature

Rutsch, Fina and Freitag, [Structural topology optimization with simultaneous
stress and displacement constraints considering multiple load cases](https://doi.org/10.1007/s00158-024-03954-0)
(2025), study local stress and displacement constraints across load cases.
Their L-shaped and two-span examples use a volume objective and an augmented
Lagrangian treatment of local constraints. This cantilever uses a compliance
objective, a regional KS stress measure and MMA. It is an internal verification
example and does not reproduce their numerical results.

## Verification

On the 8×4 Q1 grid, the 80-update Serial run gives compression compliance
7.67766 → 4.33254, compression KS stress 1.17805 → 1.08000 (limit 1.08),
and transverse displacement 265.137 → 158.076 (limit 210). Volume is
0.400000 against 0.4. The stress constraint is active at the final iterate.
The run reaches its fixed update budget, so these results do not establish
stationarity or mesh convergence.

Independent dense Q1 solves check the initial and final responses to a
maximum relative error of 1.27e-8. A finite-difference MMA subproblem checks
the first update. Reversing case and constraint order or changing explicit
weights leaves that update unchanged. Serial and CUDA have identical exported
density fields and a maximum normalized history difference below 3.5e-9.
The solve trace checks two state solves and one adjoint for each selected
response per evaluation. Relaxing only the transverse bound or only the
compression stress bound changes the first physical density by up to 0.08252
or 0.03785 respectively. Both controls pass the independent first-step check
on both backends. The final 80-update transverse bound is inactive.

```bash
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_scoped_compression.py /tmp/scoped-serial --run serial
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_scoped_compression.py /tmp/scoped-cuda --run cuda
build/reference-venv/bin/python benchmarks/check_scoped_compression.py /tmp/scoped-serial --compare /tmp/scoped-cuda
```

[Serial checks](../docs/assets/data/scoped-compression-20261224/serial-checks.json)
· [CUDA checks](../docs/assets/data/scoped-compression-20261224/cuda-checks.json)
· [Backend comparison](../docs/assets/data/scoped-compression-20261224/parity.json)

## Both constraints active

The [tightened case](../cases/elasticity-compression-transverse-tight-2d.json)
starts from the exported design of the 80-update example above. The
[archived seed](../cases/initial-designs/compression-transverse-80.json)
is regenerated and checked by the verification script. Starting from a
uniform field with a displacement limit of 150 made the initial MMA move
infeasible. The warm start allows the tighter limit to be approached within
the move bounds.

With 80 additional updates, compression compliance changes from 4.33254
to 4.34655. The compression KS stress finishes at 1.08000 against 1.08,
and transverse displacement finishes at 149.99994 against 150. Volume is
0.400000. Both response constraints are active to the stated numerical
tolerance. Intermediate nonlinear residuals can be positive. The run reaches
its update limit and provides no stationarity or mesh-convergence certificate.

Independent Q1 checks have maximum relative error below 4.5e−8 on both
backends. Each evaluation records two state solves and two scoped adjoints.
The maximum exported density difference is 2.98e−8. The
independent finite-difference MMA subproblem checks the first warm-start
update to 1.06e−7 in physical density. Both response constraints and volume
are active in that subproblem.

[Serial checks](../docs/assets/data/scoped-tight-20261224/tight-verify-serial.json)
· [CUDA checks](../docs/assets/data/scoped-tight-20261224/tight-verify-cuda.json)
· [Backend comparison](../docs/assets/data/scoped-tight-20261224/tight-verify-parity.json)
· [Final field and histories](../docs/assets/data/scoped-tight-20261224/elasticity-compression-transverse-tight-2d.optimization.json)

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
$PY benchmarks/check_scoped_tight.py /tmp/tight-serial --run serial
$PY benchmarks/check_scoped_tight.py /tmp/tight-cuda --run cuda
$PY benchmarks/check_scoped_tight.py /tmp/tight-serial --compare /tmp/tight-cuda
```

## Independent stationarity estimate

The warm-started final raw design is also checked with central finite
differences through the density filter and independent Q1 responses.
Two difference steps agree within 1.3e−8 on both backends. A nonnegative
multiplier fit gives a maximum unit-step projected Lagrangian residual
of 0.005153, complementarity residual 2.34e−6 and no positive inequality
residual. The objective gradient is divided by its largest absolute
component before fitting. The volume and the two response inequalities
have positive fitted multipliers. This is a local numerical estimate for
the 8×4 design, with no global-optimality or mesh-convergence claim.

[Serial audit](../docs/assets/data/scoped-stationarity-20261224/serial-audit.json)
· [CUDA audit](../docs/assets/data/scoped-stationarity-20261224/cuda-audit.json)

```sh
OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/check_scoped_stationarity.py \
  docs/assets/data/scoped-stationarity-20261224/serial-design.json \
  --output /tmp/scoped-stationarity.json
```
