# Sampled 2D level-set reinitialization

`reinitialize_signed_distance_2d` converts a sampled field into nodal distances from the checked piecewise-linear interface preview. It preserves the input bounds and grid, applies the original nodal sign, and rejects fields without a resolvable interface. The utility computes exact Euclidean distance to the preview's line segments at each node using a segment AABB hierarchy; it does not recover the unknown continuous boundary exactly or evolve the interface with a Hamilton-Jacobi equation. The hierarchy has O(S log S) construction for S segments and prunes distance queries by bounding-box lower bounds. Worst-case query cost remains linear in S.

The analytic circle regression uses an 81×81 grid on [-1,1]² and radius 0.63. It reports:

- zero nodal sign mismatches;
- maximum near-interface nodal distance difference from the original circle field: 2.05501e−4;
- midpoint-estimated area: 1.24655 before and 1.24632 after redistancing;
- polygonal preview perimeter: 3.95803 before and 3.95766 after;
- mean bilinear gradient magnitude in the narrow band: 0.999855 over 1,904 samples.

A brute-force oracle on the 81×81 case matches BVH distances to 2.22e−16; it evaluates 101,838 segments versus 1,338,444 for scanning all 204 segments at all 6,561 nodes. A 257×257 circle uses 644 interface segments and 66,049 nodal queries: the BVH evaluates 1,552,617 segments versus 42,535,556 for a full scan (27.4× fewer), with sampled area 1.24690 before and 1.24686 after reinitialization. This verifies analytic initialization and redistancing at two grid sizes; it does not test PDE shape derivatives, interface motion, hole seeding, or conservation over an evolution sequence. The query count is a deterministic work measure; a broader time and memory qualification remains open. Reproduce with the serialized target `python3 tools/cmake_build.py build/repo-serial --target test_levelset_reinitialization2d --parallel 1` and focused CTest `ctest --test-dir build/repo-serial -R '^levelset_reinitialization2d$' --output-on-failure`.
