# Translated circle interface refinement

The `levelset_translation2d` test starts with a radius-0.57 circle in
[-1,1]². Its nodal speed is the normal component of a unit translation
along x. One area-controlled update is compared with the exact translated
circle by sampling the updated field on the analytical contour at 360 angles.

| Nodes per axis | Time step | Maximum field error | RMS field error |
| --- | --- | --- | --- |
| 33 | 0.04 | 1.49494e−3 | 7.45188e−4 |
| 65 | 0.02 | 3.77288e−4 | 1.93398e−4 |
| 129 | 0.01 | 7.69183e−5 | 3.76719e−5 |

Both builds pass the maximum-error reduction and sampled area-error gates.
The time step decreases with grid spacing, so this experiment measures
combined refinement for one step. Field error approximates geometric distance
near this signed-distance contour. It does not establish spatial order
independently, long-time stability or convergence for general contours.
Midpoint area sampling introduces quantization into the scalar correction.

The [test logs](../docs/assets/data/levelset-translation-20261224/) record
both builds. Reproduce with a configured build tree.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
cmake -S . -B BUILD
python3 tools/cmake_build.py BUILD --target test_levelset_translation2d --parallel 1
ctest --test-dir BUILD -R '^levelset_translation2d$' -V
```
