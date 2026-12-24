# Updated complete build verification

After the sampled-stress reporting and discrete shape-direction changes,
both complete builds passed with one compile job under the 4 GiB cap.
The sequential headless suites passed 301 Serial-build tests in 306.44 s
and 535 CUDA-build tests in 531.12 s.

The first Serial suite caught an incorrect sign in the new minimum-principal
test assertion. The assertion now converts the signed minimum to the
aggregation convention. Both complete suites were rerun successfully.

The [logs](../docs/assets/data/full-suite-verified-20261224/) capture
registered test results. The 3D principal trajectory and continuous
stress qualification limitations remain as described in the bracket reports.
