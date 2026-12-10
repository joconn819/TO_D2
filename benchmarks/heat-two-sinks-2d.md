# Two-sink square heat integration diagnostic

## Scope

This case integrates simultaneous finite sink patches on the left boundary of a generated 2D conformal square. It is an internal adaptation used to exercise case parsing, sink-region assembly, explicit solid attachments, realization, and an independent heat solve. It is not a reproduction of a published benchmark, and it is not a converged or volume-qualified design.

The case is `cases/heat-two-sinks-2d.json`: Q1 heat conduction on 24×16 cells, uniform volumetric heat source, thermal-compliance objective, NAND formulation, OC updates, and two x-min sink intervals centered at y=0.25 and y=0.75 with width 0.125 each. The design target is 40% volume. Multi-sink input is currently supported for 2D heat NAND; SAND and per-sink response accounting are not implemented.

## Results

The bounded eight-update CPU Serial run reduced the objective from 7.09042484 to 1.96580649 and maintained volume 0.4. It is an integration probe only. Both sink patches map to four boundary cells, and both patches are retained in the realized solid.

The independent solid-only heat solve uses 348 unknowns and reports thermal compliance 0.30804183, maximum temperature 0.54020309, free residual 4.22e-10, and relative heat imbalance 4.01e-14. Total generated heat (0.77083333) matches the total heat rate through the sinks. Individual sink heat rates are not yet reported.

A 0.5 threshold produced two disconnected components and correctly failed realization's one-component invariant. The case therefore uses threshold 0.2 as a connected-body diagnostic. The resulting watertight STL retains 296 of 384 cells, or 77.0833% area, above the 40% design target. This substantial threshold-volume overshoot means the result is not volume-qualified. Threshold choice is not presented as an optimization improvement.

## Verification and next work

The schema suite, case run, and output checker pass under an 8 GiB address-space cap. The output checker verifies both sink attachments, a single connected boundary loop, watertight realization, solid-only reanalysis, and global heat balance. CPU and CUDA-enabled builds exercise the same feature through the Serial backend; this case does not claim a CUDA PDE solve.

Next: expose per-sink integrated heat rates, add a manufactured/fixed-field two-sink reference, compare thresholds against a connected volume-preserving realization strategy, and qualify a refined mesh. Keep SAND rejection explicit until multi-patch constraint derivatives are implemented.
