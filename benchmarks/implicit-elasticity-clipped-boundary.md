# Clipped sampled elasticity boundary reference

## Scope

The fixed-density sampled elasticity case now tags background-box sides 10–13 and applies symmetric vector Nitsche displacement data to the level-set-inside part of selected sides. Selected data uses the same affine manufactured displacement as the embedded interface. Unselected physical box portions have natural zero traction. The case rejects selected tags with no physical boundary measure, reports the selected measure, and marks whether all physical box portions received manufactured displacement data.

The clipped reference is a 33×29 ellipse field on `[-0.4,1.2] × [-1.1,1.1]`; the ellipse crosses the x-min side, and tag 10 supplies affine displacement there. All physical exterior portions are prescribed, so the manufactured field remains applicable. This is fixed-density verification, not an optimizer or preconditioner study.

## Results

The clipped run has 896 background cells, 276 active cells, 62 intersected cells, 628 displacement DoFs, selected x-min measure `0.7140497291`, and zero intersected cells with empty interface quadrature. L2 displacement error is `5.76325e-9`, relative algebraic residual is `2.46960e-16`, relative traction error is `2.46850e-3`, and normalized force imbalance is `6.58138e-5`. The result reports `manufactured_boundary_complete=true`.

The enclosed 33×29 ellipse was rerun as a regression: 217 active cells, 502 DoFs, zero selected box measure, L2 error `1.82846e-8`, residual `2.78508e-16`, traction error `1.66239e-3`, and force imbalance `1.51844e-5`.

The minimum cut fraction is a 12×12 midpoint estimate and can round to zero for very small cuts. Empty interface quadrature is rejected, but this does not establish cut-conditioning robustness. No ghost stabilization or density optimization is included. For cases with unselected physical box portions, `manufactured_boundary_complete=false`; target-field error metrics then do not represent a fully prescribed affine manufactured solution.

## Reproduction

```sh
python3 tools/topd2.py validate cases/implicit-clipped-ellipse-elasticity-reference.json
python3 tools/topd2.py run cases/implicit-clipped-ellipse-elasticity-reference.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-clipped-elasticity-reference
```

Inputs and results for both clipped and enclosed cases are archived in [`docs/assets/data/implicit-elasticity-clipped-boundary/`](../docs/assets/data/implicit-elasticity-clipped-boundary/). The serialized build, case validation, and bounded fixed-density runs succeeded; no optimizer or test suite was run.
