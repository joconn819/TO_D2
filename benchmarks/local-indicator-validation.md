# Frozen-field indicator validation

Sixteen synthetic frozen designs test the existing adaptive indicators
on 8×8 and 6³ grids for heat and elasticity. The four fields are a
gradient, circular inclusion, stripes and seeded random density. The
reference solves each coarse Q1 problem and its uniform subdivision with
the same physical coefficient field. Parent energies sum to the nested
compliance difference within the check tolerance.

| Physics | Unweighted rank correlation range | Selected energy fraction range |
|---|---:|---:|
| Heat 2D | −0.108 to 0.625 | 0.179 to 0.435 |
| Heat 3D | 0.058 to 0.639 | 0.139 to 0.230 |
| Elasticity 2D | 0.331 to 0.596 | 0.399 to 0.543 |
| Elasticity 3D | 0.335 to 0.688 | 0.247 to 0.426 |

The coefficient-weighted heat policy improves capture on seven of the
eight heat fields. On the 3D random field it captures 0.161 versus
0.176 for the unweighted policy. The results do not establish a reliable
error bound or universal superiority. Selection checks allow numerically
indistinguishable indicator ties.

Run `python3 benchmarks/validate_local_indicators.py --executable BUILD/topd2
--output OUTPUT.json` with NumPy and SciPy. The
[summary](../docs/assets/data/local-indicator-validation-20261224/summary.json)
records each field. The native selection and independent energy identity
checks run within the individual indicator scripts.
