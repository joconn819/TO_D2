# Separate compression and transverse loads on L-brackets

The [2D case](../cases/l-bracket-compression-transverse-2d.json) and
[3D case](../cases/l-bracket-compression-transverse-3d.json) use a shared
density and stiffness operator with two independent load solves. The
compression resultant acts in the negative x direction on the tagged
inner-edge patch. Its state supplies compliance and the conservative
von Mises KS stress constraint. The transverse resultant acts in y in
2D and in z in 3D. Its state supplies the point displacement magnitude
constraint. Each constraint has its own bound, scale and adjoint.
The loads are never summed.

These are small verification runs. The stress bound is close to active
at the final design. The displacement bound is satisfied and is inactive
at the final design. Both runs stop at their update limits, so they do
not establish stationarity or mesh convergence.

| Serial result | 2D | 3D |
|---|---:|---:|
| Updates | 20 | 10 |
| Compliance | 47.7070 | 761.5426 |
| KS stress / bound | 32.9545 / 33 | 104.4129 / 105 |
| Displacement / bound | 1125.9248 / 1435 | 53.2188 / 176 |
| Volume fraction | 0.399955 | 0.399791 |

Independent Q1 reassembly agrees within 1.2e−11 relative for the
reported responses. Serial and CUDA final densities differ by less
than 4e−13 in both cases. Separate regression checks compare stress
and displacement adjoints with finite differences and change the
load directions and amplitudes to check isolation.

[2D audit](../docs/assets/data/bracket-compression-transverse-20261226/2d-audit.json)
· [3D audit](../docs/assets/data/bracket-compression-transverse-20261226/3d-audit.json)
· [Archived histories and fields](../docs/assets/data/bracket-compression-transverse-20261226/)

Reproduce with the configured executables and reference Python environment.

```sh
ulimit -v 4194304
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
for dim in 2d 3d; do
  case_file="cases/l-bracket-compression-transverse-$dim.json"
  for backend in serial cuda; do
    python3 tools/topd2.py run "$case_file" --backend "$backend" \
      --executable "build/repo-$backend/projection-bin/topd2" \
      --output-dir "/tmp/bracket-$dim-$backend" --no-realization
  done
  build/reference-venv/bin/python benchmarks/check_bracket_compression_transverse.py \
    "$case_file" "/tmp/bracket-$dim-serial/l-bracket-compression-transverse-$dim" \
    "/tmp/bracket-$dim-cuda/l-bracket-compression-transverse-$dim"
done
```
