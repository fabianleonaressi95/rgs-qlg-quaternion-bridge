"""Quaternionic model of a cyclic three-branch junction.

Conventions follow docs/quaternion-conventions.md:
scalar-first Hamilton quaternions, active rotations of column vectors,
and the repository's quaternion-to-SU(2) map.

This module separates three pieces of data:
* the SO(3) action on the local transverse axes;
* its SU(2) spin lift, including the central sign;
* the independent exchange of the two sheets.

It is a finite-dimensional algebraic/topological model. It does not by
itself assert that a particular physical junction realizes this structure.
"""
from __future__ import annotations

from collections.abc import Sequence
import numpy as np

from src.binary_icosahedral import binary_icosahedral_elements, qconj, qmul


# Positive 120-degree rotation about (1,1,1). Its SU(2) lift has
# order six: Q_STAR**3 = -1 and Q_STAR**6 = +1.
Q_STAR = np.array([0.5, 0.5, 0.5, 0.5], dtype=float)
Q_STAR.setflags(write=False)


def _quaternion(values: Sequence[float] | np.ndarray) -> np.ndarray:
    """Return a finite scalar-first quaternion as a fresh float array."""
    q = np.asarray(values, dtype=float)
    if q.shape != (4,):
        raise ValueError("A quaternion must have exactly four components (w,x,y,z).")
    if not np.all(np.isfinite(q)):
        raise ValueError("Quaternion components must be finite.")
    return q.copy()


def quaternion_power(q: Sequence[float] | np.ndarray, exponent: int) -> np.ndarray:
    """Integer Hamilton power, including negative powers and exponent zero."""
    base = _quaternion(q)
    if isinstance(exponent, bool) or not isinstance(exponent, (int, np.integer)):
        raise TypeError("Quaternion exponent must be an integer.")
    n = int(exponent)
    if n < 0:
        norm_sq = float(np.dot(base, base))
        if norm_sq == 0.0:
            raise ZeroDivisionError("The zero quaternion has no negative powers.")
        base = qconj(base) / norm_sq
        n = -n

    result = np.array([1.0, 0.0, 0.0, 0.0])
    while n:
        if n & 1:
            result = qmul(result, base)
        base = qmul(base, base)
        n >>= 1
    return result


def conjugate_pure_axis(
    q: Sequence[float] | np.ndarray,
    axis: Sequence[float] | np.ndarray,
) -> np.ndarray:
    """Apply the active rotation q (0,axis) q^{-1}.

    The returned scalar-first quaternion remains pure up to round-off.
    The input axis magnitude is preserved; it is not silently normalized.
    """
    rotor = _quaternion(q)
    magnitude = float(np.linalg.norm(rotor))
    if magnitude == 0.0:
        raise ZeroDivisionError("The zero quaternion cannot rotate an axis.")
    rotor /= magnitude

    vector = np.asarray(axis, dtype=float)
    if vector.shape != (3,):
        raise ValueError("An axis must have exactly three components.")
    if not np.all(np.isfinite(vector)):
        raise ValueError("Axis components must be finite.")
    pure = np.concatenate(([0.0], vector))
    rotated = qmul(qmul(rotor, pure), qconj(rotor))
    rotated[0] = 0.0
    return rotated


def _su2_matrix(q: Sequence[float] | np.ndarray) -> np.ndarray:
    """Quaternion-to-SU(2) map fixed by the repository convention."""
    w, x, y, z = _quaternion(q)
    return np.array(
        [[w - 1j * z, -y - 1j * x],
         [y - 1j * x, w + 1j * z]],
        dtype=complex,
    )


def branch_spin_transitions(
    lift_signs: Sequence[int] = (1, 1, 1),
) -> tuple[tuple[np.ndarray, ...], np.ndarray]:
    """Return three SU(2) transitions and their ordered holonomy.

    Each transition is the same local cyclic lift, optionally multiplied by
    a central sign +1 or -1. Changing a lift sign changes its SU(2)
    representative but not the induced SO(3) link.
    """
    signs = tuple(lift_signs)
    if len(signs) != 3:
        raise ValueError("Exactly three lift signs are required.")
    if any(isinstance(s, bool) or s not in (-1, 1) for s in signs):
        raise ValueError("Each lift sign must be +1 or -1.")

    base = _su2_matrix(Q_STAR)
    transitions = tuple(complex(sign) * base for sign in signs)
    holonomy = transitions[0] @ transitions[1] @ transitions[2]
    return transitions, holonomy


def local_three_sector_link() -> dict:
    """Combinatorial link of three sectors meeting cyclically.

    The transverse link is the 1-skeleton of a triangle: three vertices,
    three edges, degree two at every vertex. Each edge is incident to its
    two endpoint sectors.
    """
    vertices = (0, 1, 2)
    edges = ((0, 1), (1, 2), (2, 0))
    degrees = tuple(
        sum(vertex in edge for edge in edges) for vertex in vertices
    )
    return {
        "vertices": vertices,
        "edges": edges,
        "vertex_degrees": degrees,
        "edge_sector_incidence": edges,
    }


def audit_quaternionic_three_branch_junction() -> dict:
    """Audit the local 2I lift, triangular link and independent sheet swap."""
    elements = binary_icosahedral_elements()
    distance_to_2i = float(np.min(np.linalg.norm(elements - Q_STAR, axis=1)))

    # Sheet exchange acts on C^2_sheet; spin transport acts on C^2_spin.
    # Their tensor-factor actions commute, while the SU(2) central sign
    # acts on the spin factor and is not the sheet-exchange operator.
    identity = np.eye(2, dtype=complex)
    sheet_exchange_2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sheet_exchange = np.kron(sheet_exchange_2, identity)
    spin_transport = np.kron(identity, _su2_matrix(Q_STAR))
    spin_central_sign = np.kron(identity, -identity)

    square_residual = float(
        np.linalg.norm(sheet_exchange @ sheet_exchange - np.eye(4), ord="fro")
    )
    commutator_residual = float(
        np.linalg.norm(
            sheet_exchange @ spin_transport - spin_transport @ sheet_exchange,
            ord="fro",
        )
    )
    return {
        "distance_to_2I": distance_to_2i,
        "sheet_exchange_square_residual": square_residual,
        "spin_transport_sheet_exchange_commutator": commutator_residual,
        "spin_central_sign_is_sheet_exchange": bool(
            np.allclose(spin_central_sign, sheet_exchange, atol=1e-14)
        ),
    }


__all__ = [
    "Q_STAR",
    "audit_quaternionic_three_branch_junction",
    "branch_spin_transitions",
    "conjugate_pure_axis",
    "local_three_sector_link",
    "quaternion_power",
]
