# Connected BESO manifold and realized-solid comparison

## Question

Does preventing point contacts make connected BESO exportable as a manifold STL, and how does its realized solid perform against equal-volume OC and MMA threshold designs?

## Topology rule

A four-neighbor component test prevents isolated material islands, but it still permits a 2×2 checkerboard where two diagonal material cells touch at one point. Such a pixel boundary is non-manifold. `BESO_CONNECTED` now rejects any individual addition or deletion that would create this pattern, while retaining its four-neighbor connectivity, mandatory attachments, exact discrete volume, and update budget. The CPU/CUDA regression includes a constructed deletion that would create a point contact and verifies BESO rejects it while finding a different legal deletion.

The old 128×64 connected field failed solid export with `boundary has a point contact or non-manifold vertex`. The new 128×64 run stays well-composed, exports a watertight STL, retains the load and clamp attachments, and completes independent solid reanalysis. This establishes geometry validity, not topology quality.

## Matched solid protocol

The solid comparison uses a 128×64, 2:1 cantilever with the centered 20% load patch, full-height left clamp, plane-strain material, identical solid solver and tolerances, and exactly 3,276 retained cells (39.9902% of 8,192) in each realized mask. Connected BESO uses its binary threshold 0.5. OC and MMA use thresholds 0.5096008182 and 0.5153734684, respectively, selected so that the density threshold plus automatically restored clamp/load attachment cells totals the same 3,276 cells. The continuous designs retain 3,230 threshold cells and the mandatory attachments add 46; BESO already contains all attachments and adds none.

The source OC/MMA fields use SIMP p=3 and reach 0.4 design volume. Their solve histories are optimizer-specific: OC reaches its 120-update cap and MMA stops at its 0.005 change tolerance on update 55. Connected BESO uses linear p=1, starts from the full design, and reaches its 120-update cap while changing 0.0198. These are matched realized-solid response checks, not a fully controlled optimizer ranking: startup, material interpolation, and stopping differ.

## Results

| Method | Solid compliance | Perimeter / solid cell | Member-width proxy p10 / median / p90 (cells) | Components | STL |
|---|---:|---:|---:|---:|---|
| Connected BESO with point-contact rule | 2.67064 | 0.30159 | 1 / 7.0 / 19 | 1 | Watertight |
| OC, SIMP p=3 | 2.41121 | 0.30830 | 1 / 7.25 / 15 | 1 | Watertight |
| MMA, SIMP p=3 | 2.40877 | 0.30769 | 1 / 7.25 / 15 | 1 | Watertight |

All three solid solves have recomputed free residuals below 4.8e-10 and force imbalance below 5.8e-11. BESO's solid compliance is 10.8% higher than OC and 10.9% higher than MMA. It has slightly lower exposed cell-edge perimeter, but its upper-tail member-width proxy is 19 cells versus 15. The proxy comes from the local maxima of an exact Euclidean distance transform; it includes junctions and carries about one cell of raster uncertainty. It is a comparative screening measure, not a minimum-feature guarantee.

![Equal-volume realized BESO, OC, and MMA cantilevers](../docs/assets/data/beso-solid-qualification-128x64/metrics.png)

The no-checkerboard rule changed the connected BESO field enough to lower its perimeter measure from the previous 0.394 screen to 0.302. Its density compliance is 2.63017, around 3.8% higher than the prior 2.53385 connected screen. The improvement in boundary validity and perimeter is useful, but the realized compliance and thick upper-tail members still fail the current BESO quality gate. Keep BESO experimental and unqualified.

## Reproducibility and limits

The CPU case ran one thread under an 8 GiB virtual-memory cap. The independent solid reanalysis used 7,536–7,556 DOFs, stayed below 71 MiB peak RSS, and took about 0.3 s per case. CPU and CUDA connected-BESO optimizer unit tests pass, including the checkerboard regression. The HTML report and all run inputs, output fields, realization records, STL files, residuals, and timing logs are archived under [`docs/assets/data/beso-solid-qualification-128x64/`](../docs/assets/data/beso-solid-qualification-128x64/).

The next quality work is to reduce thick junctions and upper-tail members without worsening solid response, measure sensitivity to grid refinement, and define a stop gate that does not accept an iteration-limit result. Do not infer BESO quality from connectivity or manifold STL validity alone.
