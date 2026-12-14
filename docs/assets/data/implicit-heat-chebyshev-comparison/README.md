# 192×192 sampled cut-heat Chebyshev comparison

This archive contains three shared level-set CSV inputs, nine case files, and the measured JSON summary. Each method/placement combination was run five times with the same executable and fixed-density sampled ellipse. The response fields are deterministic; the summary retains each timing sample.

Run a case from the repository root with:

```sh
python3 tools/topd2.py run docs/assets/data/implicit-heat-chebyshev-comparison/ellipse-192x192-center-0.000-0.000-chebyshev-8.json \
  --executable build/repo-serial/topd2 \
  --output-dir build/implicit-heat-chebyshev-replay
```

Chebyshev degree 6 and 8 reduce outer CG iterations on this mesh ladder, but extra matrix-vector work means measured solve and process times do not improve consistently. SSOR(ω=1.4) remains the default. This is fixed-density heat evidence and says nothing about the SAND KKT preconditioner.
