# Faceted STEP export

The optional OCP adapter converts the repository's validated ASCII STL
surface into one faceted planar STEP solid. It sews triangle faces, checks
closure, topology and self-interference, compares enclosed volume, then reads
the STEP file back and repeats the checks. Input coordinates require explicit
length units. STEP coordinates are written in millimetres.

The source STL is preserved on failure. Existing STEP destinations are
rejected. The default limit is 10,000 triangles and the input size limit is
64 MiB. Multiple shells, disconnected components and cavity shells are
outside the supported single-shell contract. Large surfaces can require a
separate CAD reconstruction workflow.

## Example

Install `cadquery-ocp` in an isolated Python environment. The verified version
was 8.0.1.1.0 with VTK 9.6.2.

```sh
python3 realization/cad_step.py \
  docs/assets/data/heat-response-constraints/3d/realization/solid.stl \
  build/heat-solid.step --units m --report build/heat-solid-validation.json
python3 tests/test_cad_step.py
```

The example's 44 triangles enclose 0.25 input cubic units. The STEP round
trip recovers 0.25. The [STEP artifact and validation](../docs/assets/data/cad-step-20261220/)
are retained with the source mesh in the linked heat realization. The tests
cover an L-shaped solid, disconnected-shell rejection and output protection.

## Physical tags on the trimmed 3D brackets

The two [volume-limited solids](l-bracket-3d-case-realization.md)
each sew into one closed shell. The recovered STEP volumes are both
0.051 m³. Topology and self-interference checks pass before writing and
after reading. These geometry checks leave the stress failures unchanged.

| Removal order | Triangles | TopSupport faces | InnerLoad faces | Seconds | Peak RSS (KiB) |
|---|---:|---:|---:|---:|---:|
| Element work | 952 | 32 | 4 | 2.18 | 376,360 |
| Density | 1,000 | 32 | 4 | 2.13 | 378,736 |

The optional [rectangle file](fixtures/bracket-cad-tags.json) maps each
name to x, y and z intervals in the STL units. Exactly one interval must
have zero length. Every selected triangular face must fit entirely in
the specified rectangle. The adapter writes names onto STEP ADVANCED_FACE
entities, then checks the geometry against each recovered name, the number
of faces and their combined area. The support area is 0.08 m² and the
inner load area is 0.01 m². Missing coverage or overlapping face assignments
reject the conversion before publication. This handles fitted planar
patches only. CAD software that merges faces may discard names.

The [archive](../docs/assets/data/bracket-step-20261221/) includes
gzip-compressed STEP files, read-back reports and process measurements.
After decompression the STEP coordinates are in millimetres.

```sh
ulimit -v 4194304
for method in work density; do
  timeout 180 python3 realization/cad_step.py \
    "docs/assets/data/bracket-trim-20261221/serial-$method/serial-$method.stl" \
    "/tmp/$method.step" --units m --tags benchmarks/fixtures/bracket-cad-tags.json \
    --report "/tmp/$method.json"
done
```
