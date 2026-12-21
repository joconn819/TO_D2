# Generated 2D heat boundary flux

The 2D assembled NAND volume-to-sink case accepts constant full-face heat
fluxes on x_max, y_min and y_max. Positive flux enters the domain. The
x_min face retains the configured zero-temperature sink patch. Other
faces remain insulated. Fluxes can be signed provided the total injected
heat is positive. The case validator rejects nonfinite and zero values,
unknown faces and unsupported combinations.

The unit-square 8×8 Q1 fixture uses unit volumetric heating and 0.5 units
of influx on x_max. The sink reaction is 1.5. For constant conductivity k,
source q and right-face influx g, the initial discrete compliance on a
unit square is (g² + gq + q²/3 − q²/(12 nx²))/k. Both backends agree
with this value within 7e−15 relative. Independent dense Q1 assembly
matches initial and final compliance within 3.1e−9, including VTU density
rounding. Two OC updates are an integration check and provide no
convergence evidence. Other boundary types and case-specific fluxes remain
open.

Run `python3 tools/topd2.py run cases/heat-boundary-flux-2d.json --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/heat-flux --no-realization`.
Check with `OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_heat_boundary_flux.py cases/heat-boundary-flux-2d.json /tmp/heat-flux`.
[Backend evidence](../docs/assets/data/heat-boundary-flux-20261221/)
