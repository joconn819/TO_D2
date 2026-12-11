# Exact clipped traction and 3D cantilever realization

## Purpose

Verify that a finite physical traction patch is integrated consistently when it cuts through boundary cells, then carry the optimized field through whole-voxel STL realization and an independent solid-only analysis. This is an internal fixed-budget reference, not a literature reproduction or a converged topology.

## Case and load contract

The checked-in [16×16×32 cantilever case](../cases/elasticity-cantilever-16x16x32-realization.json) uses a 2×1×1 domain, linear elasticity with E=1 and ν=0.3, a full x-min clamp, and a vertical traction of −1 over the centered 0.2×0.2 physical patch on x-max. The patch cuts across multiple cell faces. QGauss face integration is performed over the exact clipped rectangle on each face, so the total force is traction times patch area: −0.04. Both assembled and matrix-free right-hand-side paths use the same integration; solid-only reanalysis does too. The realization attachment tags use positive-area face-patch overlap, keeping the mask and solver boundary selections consistent.

## Optimization and realization

The CPU Serial matrix-free CG-Jacobi case runs 15 OC/SIMP updates, reaches density volume 0.4, and lowers compliance from 0.9787799461 to 0.1457791250. It stops at the 15-update cap with maximum change 0.1; convergence is not claimed. The run used an 8 GiB virtual-address-space cap, took 2:45.52 wall time, and peaked at 95,528 KiB RSS. Sixteen state solves took 303–331 iterations; the maximum recomputed relative residual was 9.98e-9 against the 1e-8 tolerance.

Threshold 0.5 on this saved field creates voxels that touch only along an edge or point and fails manifold validation. The reproducible case records threshold 0.48, which produces a closed, oriented, vertex-manifold STL. It contains 3,348 threshold-selected cells plus 320 cells added to preserve the full clamp face: 3,668 voxels total. The binary-mask volume and STL enclosed volume agree exactly at 0.8955078125. This realized volume exceeds the nominal 40% density target because whole-cell thresholding and the full-face support attachment add material; the threshold and attachment-added count are reported rather than treated as optimization volume.

## Independent solid solve

The solid-only CG-Jacobi reanalysis uses 15,498 DoFs and returns compliance 0.1079669170 and maximum displacement 2.73485009. It applies −0.04 vertical force, with +0.03999999992 support reaction. Relative free residual is 7.73e-11 and relative force imbalance is 8.41e-11. The solve takes 0.64 s and peaks at 95,140 KiB RSS.

## Updated 3D response ladder

The same clipped-integration code was used to rerun the direct Q1/Q2 and matrix-free CG-Jacobi fixed-density ladder. Its elasticity cases request one 0.25×0.25 physical patch with resultant −0.0625 on every mesh. Direct and iterative responses agree within 1.53e-12 relative; the maximum direct true residual is 6.69e-13. This removes the previous center-sampled load-area mismatch between coarse and fine rungs, but the two-rung ladder remains insufficient to establish convergence. See the [direct Q1/Q2 report](3d-q1-q2-fixed-density.md) and [solver-path comparison](3d-q1-q2-solver-path.md).

## Reproduction and artifacts

Run the case with `python3 tools/topd2.py run cases/elasticity-cantilever-16x16x32-realization.json --executable build/repo-serial/topd2 --backend serial`. Its archived case, density VTU, history, solver trace, STL, binary mask, realization record, reanalysis, timing, and run summary are under [`docs/assets/data/elasticity-cantilever-16x16x32-realization/`](../docs/assets/data/elasticity-cantilever-16x16x32-realization/). The gallery displays the STL in its interactive viewer.
