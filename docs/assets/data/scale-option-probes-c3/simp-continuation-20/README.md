# Matched 20-update SIMP continuation runs

Four CPU Serial scale runs cover 512×256 elasticity, 64×32×32 elasticity, 512×256 heat, and 40³ heat. Each uses MMA, the existing robust three-field projection and phase-field stack, and an on-the-fly filter. SIMP exponent continues from 1 to 3 over updates 1–12 and remains at 3 for updates 13–20. Each run is archived by physics and dimension with its exact case, scale manifest, per-update history, linear-solve trace, summary, timing, and GNU time record. See the matched report `benchmarks/simp-ramp-continuation-20.md`.
