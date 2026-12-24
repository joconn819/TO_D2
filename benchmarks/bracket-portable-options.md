# Portable bracket option checks

The bounded 2D stress case runs with CG-Jacobi, plain CG and the
portable operator spelling on both builds. Final compliance, stress and
volume agree within 1e−5 scaled tolerance. The 3D case exercises the
portable solver on both builds. Its results are recorded separately.
The run uses two updates and does not qualify convergence.

```sh
for b in serial cuda; do
  build/reference-venv/bin/python benchmarks/check_bracket_portable_options.py \
    build/repo-$b/projection-bin/topd2 $b /tmp/options-$b
done
```

The plane-strain stress constraint variant remains outside the validated
case contract. A probe was rejected before solving.
