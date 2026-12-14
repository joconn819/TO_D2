# Sampled cut-elasticity fixed-density case

## Scope

This increment connects a sampled signed-distance CSV to the existing Q1 plane-strain immersed-boundary reference solver. It is a bounded fixed-density case-loading check, not an optimization or a cut-conditioning qualification. The production SAND solve remains stopped.

The case uses a 33×29 nodal ellipse grid over `[-1.2,1.2] × [-1.1,1.1]`, with `E=1`, `ν=0.3`, symmetric Nitsche penalty 40, and affine displacement data. The sampled domain must lie strictly inside the background box because clipped exterior elasticity conditions are not implemented. The serial direct solve is capped at 10,000 input samples and 12,000 displacement DoFs. Every intersected cell must have nonempty interface quadrature.

## Result

The fixed-density run produced 896 background cells, 217 active cells, 62 intersected cells, no intersected cells with empty surface quadrature, and 502 displacement DoFs. The L2 displacement error is `1.828460760128714e-8`; the relative algebraic residual is `2.785079314837297e-16`; relative boundary traction error is `1.6623857206363236e-3`; normalized force imbalance is `1.5184388003298162e-5`. These reproduce the prior manufactured ellipse check.

The minimum cut-volume field is explicitly an estimated midpoint-sampling diagnostic; for this grid its minimum estimate is zero because a very small cut can contain no midpoint samples. It is not used as an exact volume fraction or as evidence of conditioning. No ghost stabilization, optimization, or preconditioner comparison is included.

## Reproduction

```sh
python3 tools/topd2.py validate cases/implicit-ellipse-elasticity-reference.json
python3 tools/topd2.py run cases/implicit-ellipse-elasticity-reference.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-sampled-elasticity-reference
```

The archived input and output are in [`docs/assets/data/implicit-elasticity-sampled-case/`](../docs/assets/data/implicit-elasticity-sampled-case/). Case configuration, the app entry point, and the serialized `topd2` build were verified; no optimizer or test suite was run.
