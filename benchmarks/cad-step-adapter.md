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
