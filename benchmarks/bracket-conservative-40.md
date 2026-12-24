# Conservative principal-stress bounds on L-brackets

The 2D and 3D pilots now have matched conservative-KS cases for maximum
and minimum principal stress. Each bound is shifted from its normalized
pilot by the exact `log(N)/p` offset. This preserves the original
feasible set for fixed samples while making the reported bound a
conservative bound on the selected quadrature extremes. It does not
bound stress between samples or in a realized solid.

All runs used 40 updates, p=2, colored portable operators and a 300 s
per-run cap. Independent Q1 reanalysis verified final responses and
sampled bounds. Both 2D backend pairs passed the 1e−6 trajectory gate.
The 3D maximum and minimum pairs failed it, with maximum density
differences of 0.00453 and 0.00313 respectively. Their independent
response errors were below 2e−12 relative. The runs reached the
iteration limit.

| Case | Bound | Serial sampled extreme | CUDA sampled extreme |
| --- | ---: | ---: | ---: |
| 2D maximum | 31.1034 | 30.2931 | 30.2931 |
| 2D minimum | −26.8034 | −25.3220 | −25.3220 |
| 3D maximum | 152.0966 | 151.2806 | 151.2515 |
| 3D minimum | −129.5966 | −128.6096 | −128.6279 |

The 3D CLI's minimum-principal sampled value and signed gap are now
reported with the correct sign. The audit checks these against independent
reassembly.

```sh
export OPENBLAS_NUM_THREADS=1 TOPD2_ELASTICITY_COLORING=1
python3 benchmarks/audit_bracket_principal_2d_40.py OUT2 --conservative --require-parity
python3 benchmarks/audit_bracket_conservative_40.py OUT3 --summaries OUT3
```

The [2D archive](../docs/assets/data/bracket-conservative-2d-40-20261224/)
and [3D archive](../docs/assets/data/bracket-conservative-40-20261224/)
contain histories and densities. Run each
`cases/l-bracket-{2d,3d}-{maximum,minimum}-principal-40-conservative.json`
through `tools/topd2.py run` with the matching build and backend. Set
`OUT2` and `OUT3` to the respective parent directories containing
`maximum-serial`, `maximum-cuda`, `minimum-serial` and `minimum-cuda`.
