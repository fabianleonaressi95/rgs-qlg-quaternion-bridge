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
    derivatives = np.einsum("ia,ijk->ajk", np.linalg.inv(jac), delta)
    e_centre = e.mean(axis=0)
    return area, centre, sigma, e_centre, derivatives


def triangle_p1_gradient(vertices, scalar_values):
    v = np.asarray(vertices, dtype=float)
    f = np.asarray(scalar_values)
    if f.shape != (3,) or not np.isfinite(f).all():
        raise ValueError("scalar_values must be a finite vector of length 3")
    jac = np.column_stack((v[1] - v[0], v[2] - v[0]))
    return np.linalg.solve(jac.T, np.array([f[1] - f[0], f[2] - f[0]]))


def _effective_potential(vertices, scalar_values, potential, gradient_coupling):
    if not np.isfinite(potential) or not np.isfinite(gradient_coupling):
        raise ValueError("potential and gradient coupling must be finite")
    if scalar_values is None:
        return potential
    grad = triangle_p1_gradient(vertices, scalar_values)
    # Bilinear contraction (not Hermitian) preserves holomorphic complex-step
    # differentiation for the real scalar field's analytic extension.
    return potential + 0.5 * gradient_coupling * (grad @ grad)


def barycentric_coframe_action(vertices, coframes, lapse, potential,
                               scalar_values=None, gradient_coupling=1.0):
    """Assemble N det(E) [V + lambda_g |grad f|^2/2] with Hessian correction."""
    if not np.isfinite(lapse) or lapse <= 0:
        raise ValueError("lapse must be positive")
    area, _, sigma, e_centre, derivatives = _coframe_affine_data(vertices, coframes)
    effective = _effective_potential(vertices, scalar_values, potential, gradient_coupling)
    scale = lapse * effective
    value = scale * np.linalg.det(e_centre)
    hessian = np.empty((2, 2), dtype=np.result_type(e_centre, derivatives))
    for a in range(2):
        for b in range(2):
            hessian[a, b] = scale * _mixed_det_derivative(
                e_centre, derivatives[a], derivatives[b]
            )
    return area * (value + 0.5 * np.sum(hessian * sigma))


def exact_cubic_coframe_action(vertices, coframes, lapse, potential,
                               scalar_values=None, gradient_coupling=1.0):
    """Exact cubic integral of the affine-coframe determinant times P1 gradient energy."""
    if not np.isfinite(lapse) or lapse <= 0:
        raise ValueError("lapse must be positive")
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
    effective = _effective_potential(v, scalar_values, potential, gradient_coupling)
    integral = 0.0 + 0.0j if (np.iscomplexobj(e) or np.iscomplexobj(effective)) else 0.0
    for lam, weight in zip(bary, weights):
        local_e = np.einsum("i,ijk->jk", np.asarray(lam), e)
        integral += weight * np.linalg.det(local_e)
    return area * lapse * effective * integral


def complex_step_coframe_gradient(vertices, coframes, lapse, potential,
                                  scalar_values=None, gradient_coupling=1.0, step=1e-30):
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
                    barycentric_coframe_action(vertices, ec, lapse, potential,
                                               scalar_values, gradient_coupling)
                ) / step
    return grad


def central_difference_coframe_gradient(vertices, coframes, lapse, potential,
                                        scalar_values=None, gradient_coupling=1.0, step=1e-6):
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
                plus = barycentric_coframe_action(vertices, e + d, lapse, potential,
                                                  scalar_values, gradient_coupling)
                minus = barycentric_coframe_action(vertices, e - d, lapse, potential,
                                                   scalar_values, gradient_coupling)
                grad[i, a, b] = (plus - minus) / (2.0 * step)
    return grad


def complex_steptriangle_p1_gradient(vertices, coframes, scalar_values, lapse, potential,
                                 gradient_coupling=1.0, step=1e-30):
    """Complex-step derivative with respect to the three P1 scalar nodal values."""
    f = np.asarray(scalar_values, dtype=float)
    grad = np.zeros(3)
    for i in range(3):
        fc = f.astype(complex)
        fc[i] += 1j * step
        grad[i] = np.imag(barycentric_coframe_action(
            vertices, coframes, lapse, potential, fc, gradient_coupling
        )) / step
    return grad


def central_differencetriangle_p1_gradient(vertices, coframes, scalar_values, lapse, potential,
                                        gradient_coupling=1.0, step=1e-6):
    """Independent centred finite-difference derivative in the scalar nodal values."""
    f = np.asarray(scalar_values, dtype=float)
    grad = np.zeros(3)
    for i in range(3):
        d = np.zeros(3)
        d[i] = step
        plus = barycentric_coframe_action(vertices, coframes, lapse, potential,
                                          f + d, gradient_coupling)
        minus = barycentric_coframe_action(vertices, coframes, lapse, potential,
                                           f - d, gradient_coupling)
        grad[i] = (plus - minus) / (2.0 * step)
    return grad


def audit_barycentric_coframe_variation(vertices, coframes, lapse=1.2, potential=0.37,
                                        scalar_values=None, gradient_coupling=1.0):
    """Compare corrected action, exact cubic integral and independent field variations."""
    approx = barycentric_coframe_action(vertices, coframes, lapse, potential,
                                         scalar_values, gradient_coupling)
    exact = exact_cubic_coframe_action(vertices, coframes, lapse, potential,
                                       scalar_values, gradient_coupling)
    grad_cs = complex_step_coframe_gradient(vertices, coframes, lapse, potential,
                                             scalar_values, gradient_coupling)
    grad_fd = central_difference_coframe_gradient(vertices, coframes, lapse, potential,
                                                   scalar_values, gradient_coupling)
    scalar_error = None
    if scalar_values is not None:
        scalar_cs = complex_steptriangle_p1_gradient(vertices, coframes, scalar_values,
                                                  lapse, potential, gradient_coupling)
        scalar_fd = central_differencetriangle_p1_gradient(vertices, coframes, scalar_values,
                                                        lapse, potential, gradient_coupling)
        scalar_error = float(np.max(np.abs(scalar_cs - scalar_fd)))
    return {
        "barycentric_corrected_action": float(np.real(approx)),
        "exact_cubic_cell_action": float(np.real(exact)),
        "cubic_quadrature_remainder": float(np.real(exact - approx)),
        "gradient_complex_step_fd_max_abs": float(np.max(np.abs(grad_cs - grad_fd))),
        "gradient_complex_step": grad_cs.tolist(),
        "gradient_central_difference": grad_fd.tolist(),
        "scalar_gradient_fd_max_abs": scalar_error,
        "scope": "2D triangle with affine 3x3 spatial coframe; not 4D Lorentzian Cartan gravity",
    }
