# Connected BESO exchange acceptance screen

## Question

Can a connected add/remove exchange that worsens the sensitivity-ranked objective explain the oversized webs in the 128×64 result?

## Change and matched run

`BESO_CONNECTED` now accepts a fixed-volume exchange only when the added cell's temporally averaged, density-filtered score exceeds the removed cell's score. Connectivity, attachment, checkerboard, tabu, volume, and flip-budget checks still apply. The Serial executable was rebuilt with one build job, then the existing 128×64 case was rerun under an 8 GiB virtual-memory cap and one BLAS/OpenMP thread. The input, solver, filter, target volume, and 500-update cap match the published cycle-detection run.

## Result

The run again detected the same four-update cycle at updates 179–183, selected update 113, and ended with density compliance 2.407190716074939 at volume fraction 0.39990234375. The output's decoded binary density bytes are identical to the archived CPU field. Thus this acceptance guard is a useful consistency rule, but it does not change this design or explain its thick members. The archived independent solid reanalysis remains applicable to the identical selected field: compliance 2.41324 and p90 width 15 cells.

## Conclusion and next step

Do not describe this as a topology-quality improvement. Keep the BESO gate failed. The problem needs a feature-size-aware objective or a different search strategy, evaluated on matched volume with both solid response and width/perimeter measures. Validate the feature metrics across grid refinement before promoting any BESO result.
