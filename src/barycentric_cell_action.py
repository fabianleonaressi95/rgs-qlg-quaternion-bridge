"""Barycentric-covariance correction in a cellwise coframe action.

This module implements a 2D triangular cell with an affine 3x3 spatial
coframe. The local density is N*V*det(E(x)); its barycentre/Hessian
approximation is compared with the exact degree-three barycentric integral.
It is a spatial constitutive cell, not a 4D Lorentzian Cartan action.
"""
from __future__ import annotations

from itertools import permutations
import numpy as np


def _permutation_sign(p):
    inversions = sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
    return -1.0 if inversions % 2 else 1.0


_PERMS = tuple((p, _permutation_sign(p)) for p in permutations(range(3)))


def _mixed_det_derivative(e, d, f):
    """Return d² det(e)[d,f], the symmetric mixed directional derivative."""
    total = 0.0 + 0.0j if any(np.iscomplexobj(x) for x in (e, d, f)) else 0.0
    for p, sign in _PERMS:
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                k = 3 - i - j
                total += sign * d[i, p[i]] * f[j, p[j]] * e[k, p[k]]
    return total


def triangle_geometry_2d(vertices):
    """Return (area, centroid, 2x2 covariance) for a nondegenerate triangle."""
    v = np.asarray(vertices, dtype=float)
    if v.shape != (3, 2) or not np.isfinite(v).all():
        raise ValueError("vertices must be a finite array with shape (3,2)")
    jac = np.column_stack((v[1] - v[0], v[2] - v[0]))
    area = 0.5 * abs(float(np.linalg.det(jac)))
    if area <= 1e-14:
        raise ValueError("degenerate triangle")
    c = v.mean(axis=0)
    centred = v - c
    sigma = centred.T @ centred / 12.0
    return area, c, sigma


def _coframe_affine_data(vertices, coframes):
    v = np.asarray(vertices, dtype=float)
    e = np.asarray(coframes)
    if e.shape != (3, 3, 3) or not np.isfinite(e).all():
        raise ValueError("coframes must be finite with shape (3,3,3)")
    area, centre, sigma = triangle_geometry_2d(v)
    jac = np.column_stack((v[1] - v[0], v[2] - v[0]))
    # E(x)=E0 + (x-x0)_a D_a, with D_a = dE/dx_a.
    delta = np.stack((e[1] - e[0], e[2] - e[0]), axis=0)
    derivatives = np.einsum("ab,bij->aij", np.linalg.inv(jac), delta)
    e_centre = e.mean(axis=0)
    return area, centre, sigma, e_centre, derivatives


def barycentric_coframe_action(vertices, coframes, lapse, potential):
    """Second-order barycentre/Hessian approximation to integral N*V*det(E(x))."""
    if not np.isfinite(lapse) or lapse <= 0 or not np.isfinite(potential):
        raise ValueError("lapse must be positive and potential finite")
    area, _, sigma, e_centre, derivatives = _coframe_affine_data(vertices, coframes)
    scale = lapse * potential
    value = scale * np.linalg.det(e_centre)
    hessian = np.empty((2, 2), dtype=np.result_type(e_centre, derivatives))
    for a in range(2):
        for b in range(2):
            hessian[a, b] = scale * _mixed_det_derivative(
                e_centre, derivatives[a], derivatives[b]
            )
    return area * (value + 0.5 * np.sum(hessian * sigma))


def exact_cubic_coframe_action(vertices, coframes, lapse, potential):
    """Exact integral of N*V*det(E(x)); det of affine 3x3 E is cubic."""
    if not np.isfinite(lapse) or lapse <= 0 or not np.isfinite(potential):
        raise ValueError("lapse must be positive and potential finite")
    v = np.asarray(vertices, dtype=float)
    e = np.asarray(coframes)
    if e.shape != (3, 3, 3) or not np.isfinite(e).all():
        raise ValueError("coframes must be finite with shape (3,3,3)")
    area, _, _ = triangle_geometry_2d(v)
    bary = (
        (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
        (0.6, 0.2, 0.2),
        (0.2, 0.6, 0.2),
        (0.2, 0.2, 0.6),
    )
    weights = (-27.0 / 48.0, 25.0 / 48.0, 25.0 / 48.0, 25.0 / 48.0)
    integral = 0.0 + 0.0j if np.iscomplexobj(e) else 0.0
    for lam, weight in zip(bary, weights):
        local_e = np.einsum("i,ijk->jk", np.asarray(lam), e)
        integral += weight * np.linalg.det(local_e)
    return area * lapse * potential * integral


def complex_step_coframe_gradient(vertices, coframes, lapse, potential, step=1e-30):
    """Numerically evaluate the analytic derivative using complex-step differentiation."""
    e = np.asarray(coframes, dtype=float)
    if e.shape != (3, 3, 3) or not np.isfinite(e).all():
        raise ValueError("coframes must be finite with shape (3,3,3)")
    if step <= 0 or not np.isfinite(step):
        raise ValueError("step must be finite and positive")
    grad = np.zeros_like(e)
    for i in range(3):
        for a in range(3):
            for b in range(3):
                ec = e.astype(complex)
                ec[i, a, b] += 1j * step
                grad[i, a, b] = np.imag(
                    barycentric_coframe_action(vertices, ec, lapse, potential)
                ) / step
    return grad


def central_difference_coframe_gradient(vertices, coframes, lapse, potential, step=1e-6):
    """Independent centred finite-difference derivative for audit/testing."""
    e = np.asarray(coframes, dtype=float)
    if e.shape != (3, 3, 3) or not np.isfinite(e).all():
        raise ValueError("coframes must be finite with shape (3,3,3)")
    if step <= 0 or not np.isfinite(step):
        raise ValueError("step must be finite and positive")
    grad = np.zeros_like(e)
    for i in range(3):
        for a in range(3):
            for b in range(3):
                d = np.zeros_like(e)
                d[i, a, b] = step
                plus = barycentric_coframe_action(vertices, e + d, lapse, potential)
                minus = barycentric_coframe_action(vertices, e - d, lapse, potential)
                grad[i, a, b] = (plus - minus) / (2.0 * step)
    return grad


def audit_barycentric_coframe_variation(vertices, coframes, lapse=1.2, potential=0.37):
    """Compare corrected action, exact cubic integral and two independent gradients."""
    approx = barycentric_coframe_action(vertices, coframes, lapse, potential)
    exact = exact_cubic_coframe_action(vertices, coframes, lapse, potential)
    grad_cs = complex_step_coframe_gradient(vertices, coframes, lapse, potential)
    grad_fd = central_difference_coframe_gradient(vertices, coframes, lapse, potential)
    return {
        "barycentric_corrected_action": float(np.real(approx)),
        "exact_cubic_cell_action": float(np.real(exact)),
        "cubic_quadrature_remainder": float(np.real(exact - approx)),
        "gradient_complex_step_fd_max_abs": float(np.max(np.abs(grad_cs - grad_fd))),
        "gradient_complex_step": grad_cs.tolist(),
        "gradient_central_difference": grad_fd.tolist(),
        "scope": "2D triangle with affine 3x3 spatial coframe; not 4D Lorentzian Cartan gravity",
    }
