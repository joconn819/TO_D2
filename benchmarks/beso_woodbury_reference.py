"""Small dense reference for exact finite compliance changes under low-rank K updates.

This is a derivation/checking tool, not an optimizer estimator. Production FE
integration must build local element stiffness factors and validate their
constraint treatment before using this identity for BESO candidate ranking.
"""

from __future__ import annotations

import numpy as np


def woodbury_compliance_change(
    stiffness: np.ndarray,
    load: np.ndarray,
    update_basis: np.ndarray,
    signed_weights: np.ndarray,
) -> tuple[float, np.ndarray]:
    """Return exact ``Δ(fᵀK⁻¹f)`` and updated state for ``K' = K + U S Uᵀ``.

    ``update_basis`` has one column per rank-one stiffness factor and
    ``signed_weights`` contains nonzero positive (addition) or negative
    (removal) coefficients. The updated matrix must remain positive definite.
    """
    k = np.asarray(stiffness, dtype=float)
    f = np.asarray(load, dtype=float)
    u_basis = np.asarray(update_basis, dtype=float)
    weights = np.asarray(signed_weights, dtype=float)
    n = k.shape[0]
    if k.shape != (n, n) or f.shape != (n,):
        raise ValueError("incompatible stiffness and load dimensions")
    if u_basis.ndim != 2 or u_basis.shape[0] != n:
        raise ValueError("update basis must have one row per state degree of freedom")
    if weights.shape != (u_basis.shape[1],) or np.any(weights == 0.0):
        raise ValueError("each update-basis column needs one nonzero signed weight")
    if not np.allclose(k, k.T, rtol=1e-12, atol=1e-12):
        raise ValueError("stiffness must be symmetric")

    state = np.linalg.solve(k, f)
    inverse_times_basis = np.linalg.solve(k, u_basis)
    gram = u_basis.T @ inverse_times_basis
    small_system = gram + np.diag(1.0 / weights)
    correction_coefficients = np.linalg.solve(small_system, u_basis.T @ state)
    updated_state = state - inverse_times_basis @ correction_coefficients
    compliance_change = -float((u_basis.T @ state) @ correction_coefficients)
    return compliance_change, updated_state

