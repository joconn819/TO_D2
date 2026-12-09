# Independent heat reference: uniform square with a finite center sink

The new standalone Q1 heat reference was checked against the application at the uniform initial density and against an archived final optimization field. It confirms one supported thermal case with an independent fixed-field solve. It does **not** establish a Dirker–Meyer reproduction, a converged optimization, or qualification of the broader academic suite.

## Fixed-field results

| Density field | Independent Q1 thermal compliance | Application response | Relative difference | Independent max temperature | Independent free residual | Independent heat imbalance |
|---|---:|---:|---:|---:|---:|---:|
| Uniform `rho=0.1` | 556.2507013907131 | 556.2507013915232 (assembled UMFPACK) | 1.46e-12 | 640.2203743 | 5.93e-14 | 1.14e-13 |
| Archived 20-update final field | 33.656990780414255 | 33.65699081280722 (optimization’s matrix-free CG-Jacobi response) | 9.62e-10 | 77.1804503 | 2.04e-14 | 1.22e-13 |

Both fields are on the canonical 80×80 unit square, with uniform source `1`, a zero-temperature sink on `x_min` across `y=[0.475,0.525]`, insulated remaining boundaries, and conductivity `0.001 + 0.999 rho^3`. The initial independent solve generated `1.0000000000000002` heat units and extracted `0.9999999999998861`; the optimized field generated `1.0000000000000002` and extracted `0.9999999999998778`. The application direct initial solve reports a linear residual of `2.32e-12`.

The optimized design is the checked-in 20-update result with volume 0.1 and final gray fraction 0.2703125. Its optimizer stopped at the iteration limit; this comparison verifies the PDE response for that saved field and is not convergence evidence. The final VTU stores density as point data repeated at each cell's Q1 nodes. `benchmarks/extract_vtu_cell_density.py` maps every cell by its physical center into an `[y,x]` array and checks the four local point values agree before the independent solver reads the field.

## Implementation and archive

- Independent assembler and SciPy sparse direct solve: [`heat_uniform_square_center_sink_reference.py`](heat_uniform_square_center_sink_reference.py).
- VTU extraction utility (VTK Python bindings): [`extract_vtu_cell_density.py`](extract_vtu_cell_density.py).
- Frozen contract and remaining acceptance gates: [`heat-uniform-square-center-sink-reference-protocol.md`](heat-uniform-square-center-sink-reference-protocol.md).
- Raw initial and optimized reference outputs, cell arrays, source field, application direct solve, and manifest: [`docs/assets/data/heat-center-sink-independent-reference/`](../docs/assets/data/heat-center-sink-independent-reference/).

The reference assembler uses 2×2 tensor-product Gauss quadrature for Q1 elements, the same cellwise SIMP conductivity, a unit volumetric source, and the repository's face-center sink rule. Its measured initial and final responses meet the protocol's `1e-8` fixed-field tolerance by several orders of magnitude.

## Reproduction

Create the independent solve environment with `python3 -m venv build/reference-venv` and `build/reference-venv/bin/pip install -r benchmarks/reference-requirements.txt`. The VTU conversion additionally requires VTK Python bindings; the archived run used `build/visualization-venv` with VTK 9.7.

```sh
build/reference-venv/bin/python benchmarks/heat_uniform_square_center_sink_reference.py \
  --output build/heat-reference-initial.json \
  --temperature-npy build/heat-reference-initial-temperature.npy

build/visualization-venv/bin/python benchmarks/extract_vtu_cell_density.py \
  docs/assets/data/heat-center-sink-80x80-realization/density.vtu \
  build/heat-reference-final-density.npy --nx 80 --ny 80 --width 1 --height 1

build/reference-venv/bin/python benchmarks/heat_uniform_square_center_sink_reference.py \
  --density-npy build/heat-reference-final-density.npy \
  --output build/heat-reference-final.json \
  --temperature-npy build/heat-reference-final-temperature.npy
```

The application initial direct reference is archived with the case and scale manifest. See the manifest for the exact run command, executable hash, thread settings, memory, and wall time.

## Remaining gates

- Add an application fixed-density input for arbitrary saved density fields so the final field can also be checked with an application assembled-direct solve, rather than only its saved optimization response.
- Add directional derivative/gradient checks for the frozen heat case independently of the response solve.
- Keep the literature adaptation caveat. A paper-matched benchmark requires re-reading and freezing the cited paper's geometry, source, objective, and discretization before claiming reproduction.
- No independent optimizer trajectory is implemented. The current result is a fixed-density PDE-response reference only.
