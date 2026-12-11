# Gmsh named-region inspection foundation

## Scope

`python3 tools/topd2.py inspect-mesh FILE.msh` now validates Gmsh ASCII mesh files in version 2.x and 4.x. It reads physical names, node and element blocks, maps version-4 entity physical tags to their elements, rejects missing/unnamed groups and unsupported element types, checks node references and coordinates, and reports the highest-dimensional named domain groups plus lower-dimensional boundary groups. Empty declared groups and unnamed domain cells are rejected; `--dimension` and repeatable `--require-group DIM:NAME` options support case-specific preflight. It reports a corner-linearized domain measure for supported straight-sided triangle, quadrilateral, tetrahedron, hexahedron, prism, and pyramid types.

Small fixtures exercise a 2D square in MSH 2.2 and a 3D cube with named faces and volume in MSH 4.1. The measured domain areas/volumes are 1.0. Seven Python tests check both formats, physical-group counts, mesh measure, missing and empty groups, dimension/group and file-size preflight, and CLI JSON output.

## Limits

This is a validation and inspection foundation. It does not yet load external meshes into deal.II's finite-element solvers, bind named groups to supports/loads/sources/materials, or enable optimization on imported cells. Curved high-order elements are measured using their corner-node linearization; the inspector does not integrate curved geometry. Only ASCII MSH 2.x/4.x is accepted, and the current element table is an explicit subset of Gmsh types.

The next dependency is to load a named 2D mesh into a fixed-density Q1 reference solve, preserve boundary/material IDs, and compare its measure and response with an equivalent generated or manufactured reference. After that, refactor the optimizer's structured `nx*ny`/`nx*ny*nz` cell indexing to compact active-cell mappings before exposing Gmsh optimization cases.
