# Imported Gmsh heat optimization with cell roles

**Status:** first importer and role-map integration slice complete. This is not a topology-quality or optimizer-convergence qualification.

## Supported case

`topd2` accepts an imported ASCII Gmsh mesh for 2D Q1 NAND heat `volume_to_sink` optimization with OC or MMA and assembled operators. The mesh must be a complete, regular, uniform, axis-aligned quadrilateral grid with named linear boundary edges. MSH 2.2, 4.0, and 4.1 are parsed by the case validator. Every cell must have exactly one physical group; every physical cell group must map once to `design`, `nondesign_solid`, or `nondesign_void`. Every named boundary group must map to a canonical boundary ID, and one group must map to ID 4, the Dirichlet sink.

Only design cells receive optimizer variables and count toward the design volume target. Nondesign solids stay at density 1; nondesign voids stay at the configured minimum density in the heat analysis. The optimization uses the existing two-field density mapping and filter. BESO's density-weighted sensitivity filter and its settings are unchanged by this feature.

This initial slice uses a uniform heat source and one Gmsh sink group. It does not support nonuniform or multiple sources, per-case sink overrides, response constraints, refinement, triangles, curved cells, nonuniform grids, arbitrary unstructured grids, material-ID tables, or passive-role transfer through realization.

## Fixtures and run

The reproducible case is [`cases/heat-gmsh-domain-regions-2d.json`](../cases/heat-gmsh-domain-regions-2d.json). It uses a 3×2 fixture with two design cells, two fixed-solid cells, and two keep-out cells. MSH 2.2 and 4.1 versions are checked in under [`tests/fixtures/gmsh`](../tests/fixtures/gmsh/structured-roles-3x2-v2.msh). The 4.0 parser path is also covered by a generated parser fixture in the unit test.

The four-update NAND heat solve reduced thermal compliance from `308.71274342926267` to `191.50509542273448` at design volume fraction `0.5`. The Serial and CUDA histories matched at every update; the maximum objective difference was `2.84e-14`, and volume histories were identical. The MSH 4.1 fixture also completed the same Serial solve with the same final response. Both backends reported the expected `2/2/2` role counts. The CPU and CUDA design outputs used the same density-filter configuration and agreed within floating-point roundoff.

The fixture has only two design variables. Its results verify tag-to-cell ordering, fixed-role behavior, sink mapping, and backend integration; they do not demonstrate useful topology resolution or convergence.

## Validation

- `python3 -m unittest tests.test_gmsh_mesh`: 12 tests passed, including MSH 2.2/4.0/4.1, row-major mapping, nonuniform spacing, missing or duplicate cells, and missing or multiple physical tags.
- `python3 tools/topd2.py validate cases/heat-gmsh-domain-regions-2d.json --explain`: passed.
- Four-update Serial run on MSH 2.2: passed.
- Four-update CUDA run on MSH 2.2: passed; its objective history matched Serial within `2.84e-14`.
- Four-update Serial run on MSH 4.1: passed with the same final response.

The Serial build used `build/repo-serial`. The CUDA-enabled build used `build/repo-cuda-host` with the repository-local CUDA 13.3 toolkit and a 4 GiB virtual-memory limit; compilation and the tiny GPU solve ran sequentially.

## Next work

Extend active-cell maps to supported nonuniform and general conformal meshes, add material IDs and broader boundary/source/load contracts, and define conservative role transfer through refinement and realization. Add larger academic cases only after the intended imported-mesh classes and their resource envelopes are specified.
