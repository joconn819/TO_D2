# 3D Q2 32-cube fixed-density refinement

## Scope

This adds a third Q2 fixed-density rung for the 3D cube references in heat and
elasticity. Each case uses a 32×32×32 Q2 mesh, uniform density 0.4, the same
material and physical loading as the Q2 16-cube case, and matrix-free CG-Jacobi
on CPU Serial. They perform zero optimization updates. These runs extend the
discretization evidence; they are not optimized designs, literature
reproductions, or convergence certificates.

## Results

| Physics | Q2 cells | Global DoFs | Response | CG iterations | True residual | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Thermal compliance | 32³ | 274,625 | 5.133259414398 | 91 | 5.42e−11 | 29.81 s | 138,940 KiB |
| Elasticity compliance | 32³ | 823,875 | 2.396801199802 | 1,136 | 5.23e−11 | 29:46.74 | 146,028 KiB |

Relative to Q2 16³, the heat response changes by less than 1e−12 percent for
this uniform-source, full-face-sink problem. Elasticity compliance increases
0.1933%. This heat result reflects the selected full-density field and
boundary/source convention; it does not establish accuracy for optimized
fields or other heat problems. The 4 GiB process cap was applied to each run
sequentially. Measured peak resident memory remained below 150 MiB, although
the elasticity solve is expensive with this Jacobi-preconditioned operator.

The heat state also has an independent closed-form reference. With unit
volumetric source, effective conductivity 0.064936, a zero-temperature full
x_min face, and insulation elsewhere, the exact field is
`T(x)=q(2 Lx x−x²)/(2 k_eff)`. Integrating `q*T` over the unit cube gives
thermal compliance 5.133259414397764. Q2 represents this quadratic field
exactly: the Q2 16³ and 32³ responses differ from the closed form by
1.73e−16 and 8.65e−16 relative, respectively. This independently validates
only this homogeneous heat fixture; it does not extend to localized sinks or
optimized density fields.

The first elasticity attempt used the nominal 1e−10 tolerance and returned a
recomputed residual of 1.0168e−10 after 1,118 iterations. It is retained in
the archive as a near-miss, not accepted as the reference result. The checked
case requests 5e−11; its 1,136-iteration solve returned a 5.2297e−11 true
residual and is the result reported above.

The Q2 heat 32³ case also ran with the CUDA Kokkos design backend selected.
Its response was 5.1332594143977603, within 1.73e−16 relative of the CPU
Serial value; it used the same 91 iterations and a 5.42e−11 true residual.
Peak host RSS was 354,448 KiB. deal.II's finite-element operator and state
solve remain CPU-side, so this verifies backend selection and design-kernel
parity, not GPU PDE execution. The archived summary includes both backend
records.

## Preflight and resource boundary

The prior 3D Q2 cell cap applied the same eightfold penalty to iterative and
assembled solves, which blocked this 32³ matrix-free rung before allocation.
The Python case runner and compiled CLI now permit up to 32,768 cells for 3D
Q2 only when the iterative operator is matrix-free, while retaining the
conservative 8,192-cell ceiling for assembled iterative Q2 and the measured
1,024-cell ceiling for direct Q2. The new maximum is exactly the current Q1
32-cube cell budget divided by two. Only this matrix-free 32-cube rung has
been measured; larger Q2 meshes remain unqualified. The full run itself was
protected by the 4 GiB process cap.

## Reproduction and archive

Run the cases sequentially with one CPU thread and a 4 GiB address-space cap:

```sh
python3 tests/run_with_memory_limit.py --memory-mib 4096 \
  python3 tools/topd2.py run cases/heat-3d-q2-32cube-matrix-free-fixed-reference.json \
  --executable build/repo-serial/topd2 --backend serial
python3 tests/run_with_memory_limit.py --memory-mib 4096 \
  python3 tools/topd2.py run cases/elasticity-3d-q2-32cube-matrix-free-fixed-reference.json \
  --executable build/repo-serial/topd2 --backend serial
```

The summary is regenerated and checked with
`python3 benchmarks/verify_3d_q2_16_32_refinement.py`; the verifier checks the
closed-form heat response as well as the run settings, residuals, and resources.
The SVG is rendered by
`python3 benchmarks/plot_3d_q2_16_32_refinement.py`. Cases, solver traces,
application timings, GNU time output, and the failed initial-tolerance attempt
are under [`docs/assets/data/3d-q2-32cube-refinement/`](../docs/assets/data/3d-q2-32cube-refinement/).
