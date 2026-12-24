# Two-sink square heat integration diagnostic

## Scope

This case integrates simultaneous finite sink patches on the left boundary of a generated 2D conformal square. It is an internal adaptation used to exercise case parsing, sink-region assembly, explicit solid attachments, realization, and an independent heat solve. It is not a reproduction of a published benchmark, and it is not a converged or volume-qualified design.

The case is `cases/heat-two-sinks-2d.json`: Q1 heat conduction on 24×16 cells, uniform volumetric heat source, thermal-compliance objective, NAND formulation, OC updates, and two x-min sink intervals centered at y=0.25 and y=0.75 with width 0.125 each. The design target is 40% volume. Multi-sink input and per-sink solid reaction accounting are currently supported for 2D heat NAND; multi-sink SAND remains unsupported.

## Results

The bounded eight-update CPU Serial run reduced the objective from 7.09042484 to 1.96580649 and maintained volume 0.4. It is an integration probe only. Both sink patches map to four boundary cells, and both patches are retained in the realized solid.

The independent solid-only heat solve uses 348 unknowns and reports thermal compliance 0.30804183, maximum temperature 0.54020309, free residual 4.22e-10, and relative heat imbalance 4.01e-14. Total generated heat (0.77083333) matches the total heat rate through the sinks. The discrete boundary reactions assign 0.38541667 to each patch; the sum matches the global sink reaction to roundoff. Equal rates are expected here because the problem and realized shape are symmetric.

A 0.5 threshold produced two disconnected components and correctly failed realization's one-component invariant. The case therefore uses threshold 0.2 as a connected-body diagnostic. The resulting watertight STL retains 296 of 384 cells, or 77.0833% area, above the 40% design target. This substantial threshold-volume overshoot means the result is not volume-qualified. Threshold choice is not presented as an optimization improvement.

## Verification and next work

The schema suite and five targeted CTest entries pass under an 8 GiB address-space cap: CPU Serial run/output, CUDA backend run/output, and backend parity. Objective histories differ by at most 8.88e-15, volume by 3.33e-16, and maximum design change is identical. The CUDA run exercises Kokkos design kernels on the RTX 4060 Laptop GPU; deal.II assembly and PDE/reanalysis solves remain host-side. The checker verifies both sink attachments, a single connected boundary loop, watertight realization, solid-only reanalysis, per-sink reaction ordering and positivity, sum-to-global consistency, and global heat balance.

Next: add a manufactured/fixed-field two-sink reference, compare thresholds against a connected volume-preserving realization strategy, and qualify a refined mesh. Keep SAND rejection explicit until multi-patch constraint derivatives are implemented.

## Refined connected realization

The 48×32 case retains the physical sink intervals and filter radius. It
reaches the 0.01 change tolerance at update 109, with compliance 1.67984028
and volume 0.4. Independent Q1 initial and final responses agree within
5.67e−13 and 1.26e−10 relative, respectively. The reference integrates
cellwise SIMP conductivity and reports each sink reaction.

The raw threshold 0.5 fails the single-component check. A separate
postprocessing experiment selects the highest-density 614 cells, joins the
sink anchors through density weighted paths, and prunes or grows while
preserving edge connectivity. The repair changes six cells in each direction
relative to the initial selection. The resulting closed solid has area fraction
0.39973958. Its solid-only compliance is 0.0908101, generated heat is
0.39973958, and each sink removes 0.19986979. Free residual is 9.22e−11 and
heat imbalance is 1.25e−14. The source acts only on retained material in this
solid analysis; its compliance is distinct from the density objective.

The repair is a geometric heuristic and does not establish optimality or
mesh independence. The [refined archive](../docs/assets/data/two-sink-refined-20261216/)
contains the field, histories, reference, repair audit and solid artifacts.
Reproduce the mask with:

```sh
python3 tools/connect_heat_mask_2d.py cases/heat-two-sinks-2d-refined.json \
  docs/assets/data/two-sink-refined-20261216/heat-two-sinks-2d-refined.vtu /tmp/two-sink/connected
```

## 96×64 refinement, December 24

The [fine case](../cases/heat-two-sinks-2d-fine.json) doubles both cell
counts while holding the physical sink intervals, unit square, filter radius
0.12, volume target 0.4, SIMP law and change tolerance fixed. Serial and CUDA
design runs both stopped at update 159. Serial compliance was 1.680634912,
0.0473% above the 48×32 result. This comparison covers two optimized meshes
and does not establish mesh independence or stationarity.

The independent Q1 final compliance differs by 1.37e−9 relative. Across 160
history rows the maximum Serial/CUDA objective difference is 7.70e−12 and
the final density fields agree exactly. The CUDA backend executes design
kernels on the GPU. PDE assembly and solves remain on the host.

Connected-mask repair retained 2458 cells, or 0.40006510 of the square,
changing 14 cells in each direction relative to the initial selection.
Solid-only compliance was 0.08811122, maximum temperature 0.35543623,
free residual 6.76e−11 and relative heat imbalance 3.91e−14. Each sink
removed 0.20003255 heat units. The solid source acts only on retained
material, so solid compliance cannot be compared directly with the
full-domain density objective. The geometric repair is heuristic.

The [fine archive](../docs/assets/data/two-sink-fine-20261224/) contains
both histories, the Serial field, independent reference, repair and solid
records, timing logs and backend comparison. Runs used a 4 GiB address-space
cap, one thread and a 600-second timeout per backend. Serial took 5.45 s and
CUDA took 3.70 s including application overhead. These are single timings.

Reproduce from the repository root with a configured build and NumPy/SciPy
for the independent reference. Substitute the appropriate executable paths.

```sh
casefile=cases/heat-two-sinks-2d-fine.json
python3 tools/topd2.py run "$casefile" --executable BUILD/projection-bin/topd2 --backend serial --output-dir OUT/serial --no-realization
python3 tools/topd2.py run "$casefile" --executable CUDA_BUILD/projection-bin/topd2 --backend cuda --output-dir OUT/cuda --no-realization
p=OUT/serial/heat-two-sinks-2d-fine
python3 benchmarks/check_two_sink_heat.py "$casefile" "$p.vtu" "$p.optimization.json"
python3 tools/connect_heat_mask_2d.py "$casefile" "$p.vtu" OUT/connected
BUILD/projection-bin/topd2 --solid-heat-profile OUT/connected.profile.json --solid-output OUT/connected.reanalysis.json --thermal-conductivity 1 --heat-source 1 --heat-sink-y-patches-json '[{"center_y":0.25,"width_y":0.125},{"center_y":0.75,"width_y":0.125}]' --linear-solver CGJacobi --solver-tolerance 1e-8 --solver-max-iterations 1000
python3 benchmarks/compare_two_sink_refinement.py "$p" OUT/cuda/heat-two-sinks-2d-fine OUT/connected
```

## Independent solid check

The independent sparse Q1 planar-solid assembler also reanalyzed the
48×32 and 96×64 repaired masks. Compliance, maximum temperature, generated
heat and each sink reaction agree with the native solid solve within 1.7e−12
relative. The independent free residuals are below 1e−12. The
[reference archive](../docs/assets/data/two-sink-solid-reference-20261224/)
records the comparisons.

Use the resolved case and repaired profile from the preceding commands.

```sh
python3 realization/regional_solid_2d_q1.py \
  OUT/serial/heat-two-sinks-2d-fine.resolved.json OUT/connected.profile.json OUT/independent.json --connected-mask
python3 benchmarks/check_two_sink_solid.py OUT/connected.reanalysis.json OUT/independent.json
```

## 144×96 refinement, December 24

The [third mesh](../cases/heat-two-sinks-2d-finest.json) retains the same
physical problem, filter radius and stopping rule. Both backends stopped
at update 182. Serial compliance was 1.68102318, 0.0231% above 96×64.
The independent sparse Q1 result agrees within 8.09e−10 relative.
The reference switches from dense to sparse assembly above 2,500 nodes.
An asymmetric-field regression compares both implementations, including
the raw boundary-gradient diagnostic, which uses each boundary cell's
own conductivity.

The connected repair retained 5,530 cells (40.0029%) and exchanged 20
cells in each direction. Solid compliance was 0.08826027 and maximum
temperature 0.353415. Each sink removed 0.20001447 heat units.
The native free residual was 4.20e−11 and heat imbalance 1.07e−13.
Independent solid values agree within 1.27e−11 relative. Backend
histories differ by at most 1.31e−12 and final densities differ by at most 1.49e−8.

The [archive](../docs/assets/data/two-sink-finest-20261224/) includes
the fields, histories, independent results, repair and timing records.
Serial and CUDA runs took 20.00 s and 10.99 s respectively, with peak
RSS 328,564 and 426,564 KiB under the 4 GiB cap. These are single runs.
The shrinking compliance increments provide three-mesh evidence.
Stationarity, mesh-independent topology and a published benchmark
match remain unqualified.

The preceding reproduction commands apply with the finest case and
prefix substituted. SciPy is required for the sparse independent solve.
