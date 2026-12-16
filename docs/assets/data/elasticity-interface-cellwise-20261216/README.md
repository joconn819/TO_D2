# Elasticity interface cellwise conformal reanalysis — 2026-12-16

- Binary: `build/repo-serial/projection-bin/implicit_elasticity_interface_evolution`
- Binary sha256: `1a441e525e1f8bafcd7979c5c149996ce973e06db75f109208e7be8a89c7fc40`
- Git HEAD at run time: `efe38848d59a470a92ea7ec7148ef6fde077679c`
- Command: `ulimit -v 4194304; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 build/repo-serial/projection-bin/implicit_elasticity_interface_evolution /tmp/elastic-evo-publish.csv --conformal`
- Wall time: 0:02.59 (user 2.15 s, system 0.34 s), max RSS 241176 kB (~236 MiB), exit status 0 (see `resource.txt`, captured with `/usr/bin/time -v`)
- Address-space cap: 4 GiB (`ulimit -v 4194304`); one thread.

## Files

- `run.log` — stdout of the `--conformal` run (evolution steps, conformal angular/radial sweep, cellwise levels 0/1/2).
- `history.csv` — per-step compliance/area/step_size/residual history (copied from the run's CSV output).
- `resource.txt` — `/usr/bin/time -v` resource usage.

## Headline results

- `cellwise_level=0` cut_gap=0.000338469953345
- `cellwise_level=1` cut_gap=0.00583972630264
- `cellwise_level=2` cut_gap=0.00748301631025

All cut_gap values are below the 2% gate, and compliance after < before at every level.
