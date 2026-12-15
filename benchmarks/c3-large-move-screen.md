# Large-grid move-limit screen

At 512×256, OC with move limits 0.05 and 0.03 both reached the
750-update cap. Their final changes were 0.05 and 0.03, above the
0.01 stopping tolerance. The final compliances were 2.85035 and 2.84185.
Both maintained volume 0.4 and passed the 5e−9 linear residual target.

The MMA 0.03 run reached its original 350-update cap with change 0.03
and compliance 3.17032. These runs establish neither convergence nor
a preferred qualified setting. The small-grid move screens cannot be
used to close the large-grid gate.

The OC runs took 3,136 and 3,105 seconds under the 3,600-second per-case
cap. Other work ran concurrently, so wall times include resource contention.
The [raw runs](../docs/assets/data/c3-oc-mma-large-screen-20261215/oc/summary.json)
and [MMA summary](../docs/assets/data/c3-oc-mma-large-screen-20261215/mma/summary.json)
include histories, solver traces, resolved inputs and timing records.

The screen runner accepts a base case. Use the recorded executable under
the 4 GiB cap with one thread. The following commands reproduce the inputs.

```sh
python3 tools/c3_oc_move_screen.py --executable /path/to/recorded/topd2 --output /tmp/oc-large --nx 512 --ny 256 --iterations 750 --moves 0.05 0.03
python3 tools/c3_oc_move_screen.py --executable /path/to/recorded/topd2 --output /tmp/mma-large --base-case cases/c3-convergence-extended/c3-convergence-extended-elasticity-2d-stress.json --nx 512 --ny 256 --iterations 350 --moves 0.03
```
