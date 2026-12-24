# Published Q9 half-MBB comparison

Kurdi, [A Structural Optimization Framework for Multidisciplinary Design](https://doi.org/10.1155/2015/345120)
(2015), Figures 11–12, reports Q9 compliance 197.2 for the 26×78 design
grid at volume fraction 0.5 and 194.8 for 33×99. The 26×78 figures use
penalties 2.0 and 2.3, with a restart and 80 iterations for each stage.
The text specifies plane stress, unit modulus, Poisson ratio 0.3 and a
unit downward point load on the half beam.

We use the same 3:1 half domain, Q9 interpolation, volume and material
settings, reflecting the vertical coordinate to match the application's load
at the lower left. The cases use identity density mapping and 80 OC updates.
The paper does not specify every update setting or stiffness floor; our
independent OC implementation uses a 0.2 move limit and a 1e−5 floor.
The native cases start independently at uniform density. The independent
SciPy study restarts the 2.3 stage from its 2.0 design.

| Run | Compliance | Difference from published 197.2 |
|---|---:|---:|
| Native Q9, p=2.0 | 195.50260 | −0.86% |
| Native Q9, p=2.3, uniform start | 199.46080 | +1.15% |
| Independent Q9, p=2.3, restarted | 195.75789 | −0.73% |

Independent fixed-field assembly matches both native compliances within
4.9e−11 relative; free residuals are below 6.2e−12. The independent
restart's maximum residual is 6.29e−12 and both stages retain volume 0.5.
The numerical proximity is useful comparison evidence. The differing update
and restart conventions prevent an exact reproduction claim.

The [archive](../docs/assets/data/mbb-q9-kurdi-20261216/) contains native
cases, histories, fields, resource traces, the fixed-field audit and the
independent restart. Reproduce the restart and audit with NumPy and SciPy:

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/mbb_q9_kurdi_reference.py \
  --output-dir /tmp/mbb-q9-restart
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/mbb_q9_kurdi_audit.py \
  --directory docs/assets/data/mbb-q9-kurdi-20261216
```

## Second published design grid

The 99×33 Q9 case follows Figure 12 of Kurdi (2015), which reports
168 iterations and compliance 194.8 for penalty 2.0 and volume 0.5.
Our fixed-penalty, identity-mapped OC run completed 168 updates at
195.1189344, 0.164% above the reported value. Independent Q9 assembly
agrees within 1.01e−10 relative, with free residual 6.93e−12 and
vertical force imbalance 3.07e−11. The run took 61.89 s and peaked
at 184,916 KiB RSS under the 4 GiB cap.

The published update rule and floor are incompletely specified. The
numerical proximity does not establish an identical optimization
trajectory. The [archive](../docs/assets/data/mbb-kurdi-99-20261224/)
contains the native field, history and independent check. Reproduce
the independent check with:

```sh
python3 benchmarks/mbb_q9_kurdi_audit.py --fine-prefix \
  docs/assets/data/mbb-kurdi-99-20261224/mbb-q9-kurdi-99x33-p20
```
