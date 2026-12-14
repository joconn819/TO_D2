# Transferred-design nested heat optimization at 129×113

This run initializes the 129×113 nested cut-heat MMA optimizer from the latent
design density of the archived 65×57 uniform-start result. Each coarse active
cell value is copied to its 2×2 child cells, then the existing fine-grid filter
is applied. This transfers design values only; MMA asymptotes and history are
not transferred. The selected child field starts slightly above the 0.40
volume target before filtering.

## Matched 129×113 results

| Start | Updates | Initial compliance | Initial filtered volume | Final compliance | Final volume | Wall time | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|
| Uniform 0.40 | 520 | 6.35722821 | 0.400000 | 3.04844136 | 0.400000 | 30.47 s | 92,796 KiB |
| Transferred design | 137 | 3.09161191 | 0.40000334 | 3.07994612 | 0.400000 | 8.32 s | 94,760 KiB |

Both runs stop after five updates under the same `1e−3` maximum-design-change
threshold. The transferred start uses 73.65% fewer updates and 72.69% less
elapsed time in this run. Its final compliance is 1.033% higher (worse), and
peak RSS is 2.12% higher. The transfer therefore gives a faster warm start in
this single comparison, but it does not reach the same final objective. This
does not demonstrate topology or mesh convergence, nor optimizer-state
continuation.

The transferred final state has 2,641 active design cells and 2,761 state
DoFs, relative algebraic residual `1.18e−14`, and heat-balance error
`2.09e−13`. The uniform reference residual and heat-balance error are
`1.12e−14` and `1.92e−13`.

## Reproduction and files

From the repository root, regenerate the initial field and rerun the case with
a serialized build and a 4 GiB virtual-memory limit:

```sh
cmake --build build/repo-serial --target topd2 --parallel 1
python3 benchmarks/transfer_nested_design.py \
  cases/implicit-ellipse-heat-nested-nand-65x57.json \
  docs/assets/data/implicit-heat-nand-refinement-65x57/implicit-ellipse-heat-nested-nand-65x57.design.csv \
  cases/implicit-ellipse-heat-nested-nand-129x113.json \
  cases/implicit-heat-nand-129x113-from-65.json --factor 2
python3 tools/topd2.py validate \
  cases/implicit-ellipse-heat-nested-nand-129x113-from-65x57.json
ulimit -v 4194304
python3 tools/topd2.py run \
  cases/implicit-ellipse-heat-nested-nand-129x113-from-65x57.json \
  --executable build/repo-serial/topd2 \
  --gnu-time /usr/bin/time \
  --gnu-time-log docs/assets/data/implicit-heat-nand-refinement-129x113-from-65x57/app-resource.txt
```

The archive includes the case's resolved settings, staged level set and
initializer, per-update history, final latent and physical density fields,
optimization/result JSON, and GNU time resource record. The matched uniform
reference is archived in
[`../implicit-heat-nand-refinement-129x113/`](../implicit-heat-nand-refinement-129x113/).
See the [mesh refinement report](../../../../benchmarks/implicit-heat-nested-mesh-refinement.md).
