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
convergence evidence. [Named 2D loads](heat-case-boundary-flux.md) also accept separate fluxes.

Run `python3 tools/topd2.py run cases/heat-boundary-flux-2d.json --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/heat-flux --no-realization`.
Check with `OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_heat_boundary_flux.py cases/heat-boundary-flux-2d.json /tmp/heat-flux`.
[Backend evidence](../docs/assets/data/heat-boundary-flux-20261221/)

## Generated 3D boxes

For assembled NAND thermal compliance, a generated box accepts signed
fluxes on x_max, y_min, y_max, z_min and z_max. Reserve all of x_min for
the sink patch and its insulated surroundings. Set `load.boundary_fluxes`
for a single load or specify it on individual named cases. The 3D path
requires a positive volumetric source. The validator checks positive net
input from that source and face fluxes using physical areas. The native
solve also checks the integrated input. Matrix-free operators, additional
response constraints and sharp realization are outside this flux contract.

The 8×6×4 box starts at (−0.5, 0.25, 1) and measures 2 × 1.5 × 0.75.
Unit volume heating supplies 2.25. The top case adds 0.5 on x_max,
−0.12 on y_min and 0.1 on z_max. The bottom case adds 0.2 on y_max
and 0.4 on z_min and changes the sink patch. Independent Q1 reactions
recover 2.9325 and 3.75 respectively. Each named run uses eight state
solves over the initial design and three OC updates at 35% volume.

| Objective | Initial | Update 1 | Update 2 | Update 3 |
| --- | ---: | ---: | ---: | ---: |
| Top only | 200.3814 | 142.3445 | 119.9815 | 107.1854 |
| 30% bottom + 70% top | 282.9121 | 167.5052 | 138.5084 | 124.7735 |
| Largest raw response | 475.4839 | 194.7453 | 144.2079 | 155.0934 |

The bottom case controls through update two. The last worst-case update
lowers its compliance to 122.2816 and raises the top response to 155.0934.
The maximum increases, so these three steps establish no convergence.
On Serial and CUDA the largest relative true residual is below 1e−9.
An independent sparse solve distributes each surface element's heat
equally over four nodes. Repeating the full OC history with Q1 energies
and a transposed distance filter matches the objective within 3.6e−11
relative and the final density within 3.0e−8 absolute. Reading back the
rounded VTU gives at most 6.9e−9 relative response error.

From the repository root with the reference environment installed, run

```sh
export OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 OMP_NUM_THREADS=1
for b in serial cuda; do
  for c in cases/heat-{,case-}boundary-flux-3d.json docs/assets/data/heat-flux-3d-20261222/weighted.json; do
    python3 tools/topd2.py run "$c" --backend "$b" --executable "build/repo-$b/projection-bin/topd2" --output-dir "/tmp/flux-$b" --no-realization
    build/reference-venv/bin/python benchmarks/check_heat_flux_3d.py "$c" "/tmp/flux-$b"
  done
done
```

To replay the [archive](../docs/assets/data/heat-flux-3d-20261222/),
use its serial or cuda subdirectory as the checker's second argument.
