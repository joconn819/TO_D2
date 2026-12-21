# Named heat-load boundary fluxes

Generated 2D assembled NAND thermal-compliance cases may specify
`boundary_fluxes` inside each named load. The supported faces are x_max,
y_min and y_max. Positive values enter the domain, and omitted faces are
insulated. The x_min sink may independently use the existing per-case patch
override. Each case must have positive net heat input. Top-level fluxes and
named cases cannot be combined.

The 12×8 fixture uses a right-face influx for one load and a combination of
upper-face influx and right-face extraction for the other. Independent Q1
assembly checks each initial and final response and the weighted aggregate.
The two sink reactions are 2.0 and 1.475. Two OC updates establish wiring
and derivative use in the optimizer. They do not establish convergence.

Run `python3 tools/topd2.py run cases/heat-case-boundary-flux-2d.json --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/heat-case-flux --no-realization`.
Check with `OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_heat_case_boundary_flux.py cases/heat-case-boundary-flux-2d.json /tmp/heat-case-flux`.
[Backend evidence](../docs/assets/data/heat-case-boundary-flux-20261221/)
