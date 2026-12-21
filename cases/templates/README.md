# Reusable case components

The two starter cases combine named JSON files from `cases/components`.
Each component contains a `section` and `values`. Supported sections are
`mesh`, `material`, `load`, `response`, `optimization`, `domain_regions`,
and `constraints`. A case lists relative component paths in `components`.
Each section may appear once. Values in the case override component values
recursively for objects; lists and scalar values are replaced in full.

Asset paths such as `mesh.file` and `load.sampled_source` inside a component
are relative to that component. Paths written directly in the case remain
relative to the case. Normal case validation runs after expansion. The run's
resolved JSON contains the expanded values and defaults. Existing cases
without components continue to work.

For example, copy the heat template, update its component paths relative to
the new location, and override only the desired values:

```json
"load": {"sink": {"width_y": 0.3}}
```

The component's sink center is retained. Geometry and material values use
the same coordinate and unit conventions as ordinary cases.

```bash
python3 tools/topd2.py validate cases/templates/heat-volume-to-sink-2d.json --explain
python3 tools/topd2.py run cases/templates/heat-volume-to-sink-2d.json \
  --executable build/repo-serial/projection-bin/topd2 --output-dir build/template-run
```

The `--explain` report lists the selected model, optimizer capabilities,
effective subdivisions and coordinate and unit conventions. Built-in patch
coordinates and heat source boxes use normalized coordinates, while generated
mesh origins, extents, regional bounds and filter radii use physical lengths.
Supply a consistent unit system. The runner does not convert units.

The displacement-constrained elasticity template demonstrates reusable response
and constraint sections. Its resolved configuration matches the explicit
case in `cases/elasticity-displacement-constraint-2d.json`.
