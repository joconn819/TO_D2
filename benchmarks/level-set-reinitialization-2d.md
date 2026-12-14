# Sampled 2D level-set reinitialization

`reinitialize_signed_distance_2d` converts a sampled field into nodal distances from the checked piecewise-linear interface preview. It preserves the input bounds and grid, applies the original nodal sign, and rejects fields without a resolvable interface. The utility computes exact Euclidean distance to the preview's line segments at each node; it does not recover the unknown continuous boundary exactly or evolve the interface with a Hamilton-Jacobi equation. Runtime scales as O(nodes × interface segments), so the current implementation is intended for small validation grids.

The analytic circle regression uses an 81×81 grid on [-1,1]² and radius 0.63. It reports:

- zero nodal sign mismatches;
- maximum near-interface nodal distance difference from the original circle field: 2.05501e−4;
- midpoint-estimated area: 1.24655 before and 1.24632 after redistancing;
- polygonal preview perimeter: 3.95803 before and 3.95766 after;
- mean bilinear gradient magnitude in the narrow band: 0.999855 over 1,904 samples.

This verifies an analytic initial interface and one reinitialization step. It does not test shape derivatives, interface motion, hole seeding, or conservation over an evolution sequence. The performance cost also needs improvement before larger grids. Reproduce with the serialized target `python3 tools/cmake_build.py build/repo-serial --target test_levelset_reinitialization2d --parallel 1` and focused CTest `ctest --test-dir build/repo-serial -R '^levelset_reinitialization2d$' --output-on-failure`.
