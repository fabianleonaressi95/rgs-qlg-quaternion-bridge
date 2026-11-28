"""Quaternionic local resolution model for a three-sector Q6 branch.

The local replacement has three 4D sectors, three pairwise 3D interfaces,
and a common 2D core. Its transverse link is a 3-cycle (a circle), so every
interface has exactly two incident sectors. The quaternion q* in 2I gives
the cyclic sector transport. This is a local model; global compatibility
between all Q6 faces is a separate theorem obligation.
"""
from __future__ import annotations

from itertools import product
import math
import numpy as np

from src.binary_icosahedral import binary_icosahedral_elements
from src.su2_lifts import quaternion_to_su2


Q_STAR = np.array([0.5, 0.5, 0.5, 0.5], dtype=float)
PURE_AXES = np.eye(4, dtype=float)[1:]
SECTORS = (0, 1, 2)
INTERFACES = ((0, 1), (1, 2), (2, 0))


def hamilton_product(a, b):
    """Scalar-first Hamilton product."""
    aw, ax, ay, az = np.asarray(a, dtype=float)
    bw, bx, by, bz = np.asarray(b, dtype=float)
    return np.array([
        aw*bw-ax*bx-ay*by-az*bz,
        aw*bx+ax*bw+ay*bz-az*by,
        aw*by-ax*bz+ay*bw+az*bx,
        aw*bz+ax*by-ay*bx+az*bw,
    ])


def quaternion_conjugate(q):
    q = np.asarray(q, dtype=float)
    if q.shape != (4,):
        raise ValueError("quaternion must have shape (4,)")
    return q * np.array([1.0, -1.0, -1.0, -1.0])


def quaternion_power(q, n):
    if not isinstance(n, int) or n < 0:
        raise ValueError("power must be a nonnegative integer")
    result = np.array([1.0, 0.0, 0.0, 0.0])
    for _ in range(n):
        result = hamilton_product(result, q)
    return result


def conjugate_pure_axis(q, axis):
    """Return q*(0,axis)*q^{-1} as a pure quaternion."""
    v = np.asarray(axis, dtype=float)
    if v.shape != (3,):
        raise ValueError("axis must have shape (3,)")
    p = np.concatenate(([0.0], v))
    return hamilton_product(hamilton_product(q, p), quaternion_conjugate(q))


def local_three_sector_link():
    """Return the transverse link S^1 as a three-vertex, three-edge cycle."""
    return {
        "vertices": SECTORS,
        "edges": INTERFACES,
        "vertex_degrees": (2, 2, 2),
        "edge_sector_incidence": tuple((a, b) for a, b in INTERFACES),
    }


def branch_spin_transitions(spin_lift_signs=(1, 1, 1)):
    """Three cyclic SU(2) transitions, with independent lift signs ±1.

    All three transitions project to the same 120-degree SO(3) rotation.
    Their spin product is -I for signs (1,1,1); choosing a lift-sign
    cocycle with product -1 changes the spin product to +I without
    changing any SO(3) transition.
    """
    signs = tuple(int(s) for s in spin_lift_signs)
    if len(signs) != 3 or any(s not in (-1, 1) for s in signs):
        raise ValueError("spin_lift_signs must be three signs ±1")
    u = quaternion_to_su2_from_array(Q_STAR)
    transitions = [s * u for s in signs]
    spin_holonomy = transitions[2] @ transitions[1] @ transitions[0]
    return transitions, spin_holonomy


def quaternion_to_su2_from_array(q):
    q = np.asarray(q, dtype=float)
    if q.shape != (4,) or abs(np.linalg.norm(q) - 1.0) > 1e-12:
        raise ValueError("expected a unit scalar-first quaternion")
    # Same scalar-first Hamilton convention as src.su2_lifts.
    w, x, y, z = q
    return np.array([
        [w - 1j*z, -y - 1j*x],
        [y - 1j*x, w + 1j*z],
    ], dtype=complex)


def audit_quaternionic_three_branch_junction():
    """Audit 2I membership, cyclic action, local link and spin lift."""
    elements = binary_icosahedral_elements()
    membership_distance = float(np.min(np.linalg.norm(elements - Q_STAR, axis=1)))
    q2 = quaternion_power(Q_STAR, 2)
    q3 = quaternion_power(Q_STAR, 3)
    axes = np.eye(3)
    rotated = np.asarray([
        conjugate_pure_axis(Q_STAR, axes[0])[1:],
        conjugate_pure_axis(Q_STAR, axes[1])[1:],
        conjugate_pure_axis(Q_STAR, axes[2])[1:],
    ])
    expected = np.asarray([axes[1], axes[2], axes[0]])
    transitions, spin_holonomy = branch_spin_transitions((1, 1, 1))
    compensated, compensated_holonomy = branch_spin_transitions((-1, 1, 1))
    link = local_three_sector_link()
    tau_x = np.array([[0, 1], [1, 0]], dtype=complex)
    spin_sheet = np.kron(transitions[0], np.eye(2))
    sheet_exchange = np.kron(np.eye(2), tau_x)
    return {
        "q_star": Q_STAR.tolist(),
        "q_star_norm": float(np.linalg.norm(Q_STAR)),
        "distance_to_2I": membership_distance,
        "q_star_squared": q2.tolist(),
        "q_star_cubed": q3.tolist(),
        "cyclic_axis_residual": float(np.linalg.norm(rotated - expected)),
        "so3_rotation_angle": float(2.0 * math.acos(Q_STAR[0])),
        "local_link_vertices": len(link["vertices"]),
        "local_link_edges": len(link["edges"]),
        "local_link_vertex_degrees": list(link["vertex_degrees"]),
        "each_interface_has_two_sectors": all(len(x) == 2 for x in link["edge_sector_incidence"]),
        "spin_holonomy_uncompensated": spin_holonomy.tolist(),
        "spin_holonomy_uncompensated_residual_to_minus_I": float(
            np.linalg.norm(spin_holonomy + np.eye(2))
        ),
        "spin_holonomy_compensated": compensated_holonomy.tolist(),
        "spin_holonomy_compensated_residual_to_plus_I": float(
            np.linalg.norm(compensated_holonomy - np.eye(2))
        ),
        "sheet_exchange_square_residual": float(np.linalg.norm(tau_x @ tau_x - np.eye(2))),
        "spin_transport_sheet_exchange_commutator": float(
            np.linalg.norm(spin_sheet @ sheet_exchange - sheet_exchange @ spin_sheet)
        ),
        "spin_central_sign_is_sheet_exchange": False,
        "status": "LOCAL_QUATERNIONIC_JUNCTION_MODEL_GLOBAL_GLUING_OPEN",
    }
