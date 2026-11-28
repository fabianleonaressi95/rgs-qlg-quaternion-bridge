"""Lorentzian SL(2,C) / biquaternion lift built on the quaternion bridge.

Minkowski vectors are represented by Hermitian matrices X=x^0 I+x^i sigma_i.
For A in SL(2,C), X -> A X A^dagger preserves det(X)=x^T eta x.
Unit-quaternion SU(2) elements supply spatial rotations; Hermitian
exponentials supply boosts. This is an algebraic Spin+(1,3) lift, not yet
a lattice connection or a solved Cartan field.
"""
from __future__ import annotations

import numpy as np

from src.quaternionic_branch_junction import Q_STAR, quaternion_to_su2_from_array

I2 = np.eye(2, dtype=complex)
SIGMA = (
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
)
ETA = np.diag([1.0, -1.0, -1.0, -1.0])


def minkowski_to_hermitian(vector):
    """Map (t,x,y,z) to X=t I+x sigma_x+y sigma_y+z sigma_z."""
    v = np.asarray(vector, dtype=float)
    if v.shape != (4,) or not np.all(np.isfinite(v)):
        raise ValueError("Minkowski vector must be finite with shape (4,)")
    return v[0] * I2 + sum((v[k + 1] * SIGMA[k] for k in range(3)), np.zeros((2, 2), complex))


def hermitian_to_minkowski(matrix, tolerance=1e-10):
    """Recover real Minkowski coordinates from a Hermitian 2x2 matrix."""
    x = np.asarray(matrix, dtype=complex)
    if x.shape != (2, 2) or not np.all(np.isfinite(x)):
        raise ValueError("matrix must be finite with shape (2,2)")
    if np.linalg.norm(x - x.conj().T) > tolerance:
        raise ValueError("matrix must be Hermitian")
    return np.array([
        0.5 * np.trace(x).real,
        *(0.5 * np.trace(x @ sigma).real for sigma in SIGMA),
    ])


def rotation_spin_lift(quaternion):
    """Return the SU(2) matrix for a unit scalar-first quaternion."""
    q = np.asarray(quaternion, dtype=float)
    if q.shape != (4,) or abs(np.linalg.norm(q) - 1.0) > 1e-12:
        raise ValueError("rotation lift requires a unit quaternion")
    return quaternion_to_su2_from_array(q)


def boost_spin_lift(direction, rapidity):
    """Return exp(rapidity * n.sigma / 2) in SL(2,C)."""
    n = np.asarray(direction, dtype=float)
    chi = float(rapidity)
    if n.shape != (3,) or not np.all(np.isfinite(n)) or not np.isfinite(chi):
        raise ValueError("boost direction and rapidity must be finite")
    norm = float(np.linalg.norm(n))
    if norm <= 1e-14:
        raise ValueError("boost direction must be nonzero")
    n = n / norm
    n_sigma = sum((n[k] * SIGMA[k] for k in range(3)), np.zeros((2, 2), complex))
    return np.cosh(chi / 2.0) * I2 + np.sinh(chi / 2.0) * n_sigma


def sl2c_diagnostics(matrix, tolerance=1e-10):
    a = np.asarray(matrix, dtype=complex)
    if a.shape != (2, 2) or not np.all(np.isfinite(a)):
        raise ValueError("SL(2,C) matrix must be finite and 2x2")
    det_error = float(abs(np.linalg.det(a) - 1.0))
    return {"determinant_error": det_error, "is_sl2c": det_error <= tolerance}


def lorentz_matrix_from_sl2c(matrix):
    """Compute Lambda by conjugation on the four Hermitian basis matrices."""
    a = np.asarray(matrix, dtype=complex)
    if not sl2c_diagnostics(a)["is_sl2c"]:
        raise ValueError("matrix must lie in SL(2,C)")
    basis = np.eye(4)
    columns = [
        hermitian_to_minkowski(a @ minkowski_to_hermitian(e) @ a.conj().T)
        for e in basis
    ]
    return np.column_stack(columns)


def audit_lorentzian_quaternionic_lift(rapidity=0.73, direction=(1.0, -2.0, 0.5)):
    """Audit q* rotation, Lorentz boost, and their combined SL(2,C) lift."""
    rotation = rotation_spin_lift(Q_STAR)
    boost = boost_spin_lift(direction, rapidity)
    combined = boost @ rotation
    transforms = {
        "rotation": lorentz_matrix_from_sl2c(rotation),
        "boost": lorentz_matrix_from_sl2c(boost),
        "combined": lorentz_matrix_from_sl2c(combined),
    }
    diagnostics = {}
    for name, lam in transforms.items():
        diagnostics[name] = {
            "metric_residual": float(np.linalg.norm(lam.T @ ETA @ lam - ETA)),
            "determinant_error": float(abs(np.linalg.det(lam) - 1.0)),
            "orthochronous": bool(lam[0, 0] >= 1.0 - 1e-10),
        }
    x = np.array([1.7, 0.2, -0.4, 0.9])
    x_image = hermitian_to_minkowski(combined @ minkowski_to_hermitian(x) @ combined.conj().T)
    return {
        "rotation_angle": float(2.0 * np.arccos(Q_STAR[0])),
        "boost_rapidity": float(rapidity),
        "sl2c_determinant_error": sl2c_diagnostics(combined)["determinant_error"],
        "lorentz_diagnostics": diagnostics,
        "minkowski_norm_residual": float(abs(x_image @ ETA @ x_image - x @ ETA @ x)),
        "central_sign_same_lorentz_map": float(np.linalg.norm(
            lorentz_matrix_from_sl2c(-combined) - transforms["combined"]
        )),
        "status": "EXACT_FINITE_DIMENSIONAL_SPIN_PLUS_1_3_LIFT",
    }
