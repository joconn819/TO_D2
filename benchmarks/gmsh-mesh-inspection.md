# Gmsh named-region inspection foundation

## Scope

`python3 tools/topd2.py inspect-mesh FILE.msh` now validates Gmsh ASCII mesh files in version 2.x and 4.x. It reads physical names, node and element blocks, maps version-4 entity physical tags to their elements, rejects missing/unnamed groups and unsupported element types, checks node references and coordinates, and reports the highest-dimensional named domain groups plus lower-dimensional boundary groups. Empty declared groups and unnamed domain cells are rejected; `--dimension` and repeatable `--require-group DIM:NAME` options support case-specific preflight. It reports a corner-linearized domain measure for supported straight-sided triangle, quadrilateral, tetrahedron, hexahedron, prism, and pyramid types.

Small fixtures exercise a 2D square in MSH 2.2 and a 3D cube with named faces and volume in MSH 4.1. The measured domain areas/volumes are 1.0. Seven Python tests check both formats, physical-group counts, mesh measure, missing and empty groups, dimension/group and file-size preflight, and CLI JSON output.

## Limits

This is a validation and inspection foundation. Separate narrow fixed-density Q1 references now load 2D linear-quadrilateral meshes into deal.II for heat and elasticity, with named boundary tags for the supported source/sink, clamp, and traction contracts. General boundary, load, source, and material contracts remain incomplete, and imported-mesh optimization is not enabled. Curved high-order elements are measured using their corner-node linearization; the inspector does not integrate curved geometry. Only ASCII MSH 2.x/4.x is accepted, and the current element table is an explicit subset of Gmsh types.

The fixed-density heat and elasticity comparisons establish initial 2D response parity. Next broaden named-boundary and field contracts, add material-region support and 3D FE references, then refactor the optimizer's structured `nx*ny`/`nx*ny*nz` cell indexing to compact active-cell mappings before exposing Gmsh optimization cases.
