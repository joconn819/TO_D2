# BESO finite variation: Woodbury reference derivation

## Purpose and current decision

The density weighted filtered BESO visualization remains the selected reference; the unfiltered comparison looked less coherent. The unresolved issue is the discrete move ranking and resulting topology quality, not the filter the user preferred. A prior candidate-state CG pilot did not rank held-out swaps reliably, so this document defines an independent finite variation identity for the next diagnostic. It does not change BESO move selection.

The derivation follows the Woodbury method in Cunha et al. (2021), which develops finite compliance changes for binary solid/void switches. Their setting assumes linear elasticity, fixed loads, homogeneous Dirichlet conditions, and a stiffness model that is affine in binary variables. Our current experimental BESO path uses linear material interpolation (p=1) and a stiffness floor, making an affine stiffness update possible; the actual deal.II local matrices and constraints still need to be wired and independently checked.

## Exact low-rank update

Let the current constrained SPD system be

\[
K u=f, \qquad C=f^T u.
\]

Represent one or more local element stiffness changes as

\[
K'=K+U S U^T,
\]

where columns of \(U\) are embedded local element stiffness factors and diagonal entries of \(S\) are signed material changes. Positive entries add stiffness; negative entries remove it. For one equal-volume BESO swap, the basis contains the added element and removed element factors. The candidate must remain SPD.

Define \(Z=K^{-1}U\), \(G=U^TZ\), and \(q=U^Tu\). Woodbury gives

\[
u'=u-Z(S^{-1}+G)^{-1}q,
\qquad
\Delta C = f^T u'-f^Tu = -q^T(S^{-1}+G)^{-1}q.
\]

Only the small matrix associated with the affected element DoFs is inverted after solving \(KZ=U\). The identity is exact up to linear-solver and floating-point errors; unlike the current truncated candidate-state CG score, it is not a low-iteration approximation. It can still be expensive if computing all columns of \(Z\) requires many global solves. Reusing a factorization or applying selective inverse methods may change that cost, but must be measured rather than assumed.

For the paper's compliance convention \(C=\tfrac12 f^Tu\), multiply the displayed \(\Delta C\) by one half. TO_D2 reports \(f^Tu\), so its stored response uses the expression as written.

## Prototype and validation boundary

[`beso_woodbury_reference.py`](beso_woodbury_reference.py) implements the small dense identity with a mixed signed low-rank update. Its unit checks compare both estimated state and compliance change to a direct solve. These checks establish the algebra only; they do not establish an FE element-factor implementation or performance on the cantilever.

Next integrate factor extraction for the Q1 assembled 2D elasticity path, respecting clamped DoFs and the configured void stiffness. Compare every Woodbury score against direct candidate reanalysis on the already frozen five-state/eight-swap dataset. Keep one development state and the four states at iterations 41, 51, 61, and 71 held out. Report sign accuracy, within-state rank correlation, and top-candidate regret. Preserve the density weighted filter as a separate BESO ranking/smoothing operation, and leave optimizer ranking unchanged until these held-out checks pass. The estimator must not bypass exact volume, attachment, connectivity, manifold, or realized-solid qualification.

## Reference

Cunha, D. C., de Almeida, B. V., Lopes, H. N., and Pavanello, R. (2021). [Finite Variation Sensitivity Analysis for Discrete Topology Optimization of Continuum Structures](https://arxiv.org/abs/2104.04571). The paper gives both Woodbury and finite-iteration CGM approaches for compliance minimization; this repository's current warm-started candidate CG diagnostic is not a faithful implementation of its CGM derivation.
