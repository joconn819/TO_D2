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
