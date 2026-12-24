# 3D bracket sampled principal stress

The 3D bracket CLI now reports the final sampled extreme and the signed
KS-to-sample gap. For minimum principal stress the signed convention
negates the minimum before calculating the gap. The reported peak covers
the selected quadrature samples and does not certify the continuous maximum.

For N samples and parameter p, conservative KS lies between the sampled
maximum and that maximum plus log(N)/p. Subtracting log(N)/p gives the
normalized log-mean-exp response, which can fall below the sampled maximum.
The same bounds apply to negated minimum principal stress.

Two-update portable maximum-principal objective runs used 3,616 samples
and p=2. On Serial, normalized KS was 123.44152 and the sampled maximum
was 127.15360. Conservative KS was 127.53808 and the sampled maximum
was 127.15360. CUDA matched within 3e-9. These runs stop at the iteration
limit and do not establish convergence or continuous stress feasibility.

Both builds passed five focused bracket tests. The
[archive](../docs/assets/data/bracket-sampled-peak-20261224/) contains
the histories, density fields and summaries. Verify with

```sh
python3 benchmarks/check_bracket_sampled_peak.py docs/assets/data/bracket-sampled-peak-20261224
```

Run either case in `cases/l-bracket-3d-maximum-principal-portable-objective*.json`
with `tools/topd2.py run`, the matching executable, and the appropriate
backend. Set `TOPD2_ELASTICITY_COLORING=1` for the recorded runs.
