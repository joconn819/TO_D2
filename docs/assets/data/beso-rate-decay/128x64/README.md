# 128×64 BESO rate-decay runs

All three cases use CPU Serial, the connected BESO optimizer, a centered 20% end-face load, a 40% target volume, one-field sensitivity filtering with radius 4.8 cells, on-the-fly filter storage, and CGSSOR. Each was run sequentially under an 8 GiB virtual-address-space cap. Every folder includes the input and resolved case, history, linear-solve residual trace, timing, summary, density VTU, preview, and threshold topology metrics.

The 120-update run decays from 2% to 0.5% over 100 updates. The 240-update run decays from 2% to 0.5% over 200 updates. The 300-update run decays from 2% to 0.1% over 120 updates and retains that lower rate. None reached the requested eight-update no-change stability window. These are diagnostic comparisons, not converged or topology-qualified results.
