# Severe-cut elasticity Chebyshev comparison

Four fixed-density cases use the same 169×151 p1 sampled ellipse and ghost penalty γ=0.625. They compare tuned SSOR(ω=1.8) against Chebyshev degrees 2, 4 and 8. Five repeated run summaries are in [`five-repeat-results.json`](five-repeat-results.json); case inputs are in [`cases/`](cases/) and share [`p1.csv`](p1.csv).

The five-repeat medians are 56 iterations and 20.02 ms for SSOR, versus 221/124/78 iterations and 38.96/41.98/52.03 ms for Chebyshev degrees 2/4/8. All solves converge below a 9.81e−13 maximum normalized residual. This one fixed-density geometry does not qualify other loads or the SAND KKT preconditioner. See the [benchmark report](../../../../../benchmarks/implicit-elasticity-cut-chebyshev.md).
