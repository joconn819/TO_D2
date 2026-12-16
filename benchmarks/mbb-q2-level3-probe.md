# Half-MBB Q2 solid level 3 memory probe

The fixed 606-cell half-MBB mask is refined to 480×160 and analyzed with
full-material Q2 plane stress. The 316,884-DoF assembled direct solve gives
compliance 219.97327. The free residual is 3.59e−11 and vertical force
imbalance is 1.68e−9. The process uses 1,346,456 KiB peak RSS and 4.45 s
wall time under a 4 GiB address-space cap.

The response rises 1.22% from Q2 level 2 and is 0.715% above Q1 level 4
at the same DoF count. This is a fixed-mask refinement, not an optimized
mesh convergence certificate. The normal case runner retains its level 2
limit for Q2. The experimental native switch permits only this canonical
60×20 half-MBB level 3 probe; level 4 remains rejected.

```sh
ulimit -v 4194304
python3 tools/probe_mbb_q2_level3.py --executable BUILD/topd2 --output OUT
```

The [probe archive](../docs/assets/data/mbb-q2-level3-probe-20261216/)
records the command, executable and profile hashes, source hashes and
resource trace. The profile is the same one used at level 2.
