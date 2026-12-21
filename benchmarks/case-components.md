# Reusable case components

The heat volume-to-sink and elasticity cantilever starters use reusable mesh,
material and load sections. The case can override individual nested values.
See [the usage guide](../cases/templates/README.md) for resolution and path rules.

Both 40×20 cases completed five updates on Serial and CUDA. Their objective,
volume and design-change histories passed the existing backend parity check.
Both stopped at the iteration limit, so these are integration checks.

| Case | Initial objective | Final objective | Volume |
| --- | ---: | ---: | ---: |
| Heat | 62.1975 | 17.6490 | 0.4 |
| Elasticity | 21.6083 | 7.71584 | 0.4 |

Run `python3 tests/test_case_components.py` for expansion and error checks,
and `python3 tests/test_case_config.py` for existing configuration coverage.
Run each starter with `tools/topd2.py run` on both backends and compare the
history CSVs with `tests/check_backend_parity.py`.

A displacement-constrained elasticity template also shares the objective and
constraint sections. Its fully resolved case and `validate --explain`
output match the explicit case exactly. The comparison is covered by
`tests/test_case_components.py`.
