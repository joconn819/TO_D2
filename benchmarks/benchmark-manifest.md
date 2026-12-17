# Benchmark manifests

One manifest per benchmark case. The [schema](benchmark-manifest.schema.json)
defines the required fields; the [example](benchmark-manifest.example.json)
is the archived `elasticity-2d-cantilever` suite entry filled in. The
[manifests/](manifests/) directory holds one manifest per case in the frozen
[suite index](suite-manifest.json); validate all 16 with:

```sh
python3 tools/validate_benchmark_manifests.py
```

The validator checks each manifest against the schema, confirms the case
path, SHA-256, report, comparison, and classification detail match the frozen
suite index, and confirms the case inputs are unchanged. Validate a single
manifest with:

```sh
python3 -c "import json, jsonschema; jsonschema.validate(json.load(open('MANIFEST.json')), json.load(open('benchmarks/benchmark-manifest.schema.json')))"
```

## Required sections

- **Provenance** — case path and SHA-256, source revision and dirty flag,
  executable SHA-256, creation time, comparison report, and the cited source
  (or `null` for internal references).
- **Setup and units** — physics, dimension, formulation, discretization,
  units, material law, load/boundary definitions, response and constraints.
- **Mesh and filter** — mesh type and dimensions, filter radius, design
  filter, filter storage, minimum density.
- **Initial design** — uniform density or a density-field file.
- **Tolerances** — volume fraction, change tolerance, solver relative
  tolerance and iteration cap, plus the residual gate and comparison
  tolerance used for qualification.
- **Expected artifacts** — the files a run must produce: `resolved.json`,
  `optimization.json`, `timing.json`, `linear-solves.csv`, `history.csv`,
  `density.vtu`, `resource.txt`, `run.log`.
- **Run settings** — backend, optimizer, linear solver, operator
  representation, thread count, memory and time caps, realization flag.

## Classification

Every case is labeled exactly one of:

- `reproduction` — domain, boundary/load data, material law, filter,
  objective, constraints, discretization, and comparison protocol match a
  cited published benchmark.
- `adaptation` — a published setup with modified parameters or conventions.
- `internal reference` — no published source; an internal verification case.

The frozen [suite index](suite-manifest.json) uses finer labels
(`fixed-budget adaptation`, `literature-inspired`, `source-inspired adaptation`,
`internal adaptation`, `internal fixture`, `internal reference`); record the
finer label in `classification_detail`. No case in the current suite is a
`reproduction`; see the [academic coverage crosswalk](academic-benchmark-coverage.md).

## Relationship to the suite index

`suite-manifest.json` is the frozen input index (case hashes, classifications,
report links) checked by `tools/validate_benchmark_suite.py`. A manifest adds
the run-level provenance, tolerances, expected artifacts, and run settings
that the index deliberately omits. The [suite run report](benchmark-suite-run.md)
documents the archived 16-case run and its audit; the
[release evidence inventory](release-evidence.md) records the clean-checkout
reproduction procedure.

## Per-case manifests

The [manifests/](manifests/) directory contains one manifest per suite case,
generated from the archived 2026-12-16 suite run
(`docs/assets/data/benchmark-suite-20261216/`) and the frozen index. All 16
validate against the schema and match the index hashes; none is a
`reproduction`. Notes:

- `heat-2d-hotspots` records the optimized case
  (`cases/heat-two-hotspots-24x16-optimized.json`) and the replacement
  archive `docs/assets/data/hotspot-suite-20261216/heat-2d-hotspots/`; the
  suite archive holds a full-density reference run instead, and the
  replacement was produced with a dirty worktree
  (`source_worktree_dirty: true`).
- `elasticity-2d-bridge` and `elasticity-3d-bridge` use the structured
  local-elasticity transfer path (`formulation: local_transfer`, projected
  OC-like update, linear cone filter, direct `SparseDirectUMFPACK` solve);
  they produce no `timing.json` or `linear-solves.csv`.
- `elasticity-2d-l-bracket` produces no `density.vtu`, `timing.json`, or
  `linear-solves.csv`; it carries a KS von Mises stress constraint.
- `heat-2d-l-shape` uses a Gmsh mesh with physical boundary groups and an
  applied boundary flux; it additionally produces `domain-regions.json`.
