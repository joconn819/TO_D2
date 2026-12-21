# Frozen benchmark suite run

The [16-case index](suite-manifest.json) records case hashes and comparison
reports. All 16 inputs ran successfully on the Serial executable. The
[original run archive](../docs/assets/data/benchmark-suite-20261216/) contains
its input index, histories, solver traces and resource measurements. Its
hotspot entry was a full-density reference; the
[optimized replacement](heat-two-hotspots-optimized.md) and
[replacement run](../docs/assets/data/hotspot-suite-20261216/) now provide a
volume-constrained optimization. The separate hotspot archive contains both
optimized mesh levels and independent Q1 checks.

The [combined audit](../docs/assets/data/benchmark-suite-20261216/audit.json)
uses the optimized hotspot field. It checks finite objectives, final volume
within 0.001 of the upper bound, and recorded true residuals at most 1.1e−8.
The [updated audit](../docs/assets/data/benchmark-suite-20261216/response-audit.json) also checks recorded final stress and response inequalities against their bounds. Solid geometry requires separate checks. Four runs
stop at design-change tolerance; the other twelve reach their configured
budgets. Several inputs deliberately use short budgets. The individual
comparison reports carry the additional response and realization checks.
These are runnable adaptations and internal references, not 16 published
reproductions or a convergence certificate.

```sh
ulimit -v 4194304
python3 tools/validate_benchmark_suite.py
python3 tools/run_benchmark_suite.py --executable BUILD/topd2 --output OUT
python3 tools/audit_benchmark_suite.py OUT --output OUT/audit.json
```

Runs use one thread and a 120 s cap per case. Realization is disabled in the
suite run; see the linked case reports for solid analyses. The archived run
uses a replacement hotspot directory for its audit because the index was
updated after the first run.

To audit the archived runs, use the replacement case directory explicitly.

```sh
python3 tools/audit_benchmark_suite.py docs/assets/data/benchmark-suite-20261216 \
  --hotspots docs/assets/data/hotspot-suite-20261216/heat-2d-hotspots
```
