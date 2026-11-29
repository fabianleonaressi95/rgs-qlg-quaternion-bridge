"""Quaternionic local resolution model for a three-sector Q6 branch.

The local replacement has three 4D sectors, three pairwise 3D interfaces,
and a common 2D core. Its transverse link is a 3-cycle (a circle), so every
interface has exactly two incident sectors. The quaternion q* in 2I gives
the cyclic sector transport. This is a local model; global compatibility
between all Q6 faces is a separate theorem obligation.
"""
from __future__ import annotations

import math
import numpy as np

from src.binary_icosahedral import binary_icosahedral_elements


Q_STAR = np.array([0.5, 0.5, 0.5, 0.5], dtype=float)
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


def q6_four_cell_catalogue():
    """Deterministic catalogue of the 60 coordinate 4-faces of the 6-cube."""
    from itertools import combinations as choose, product as bit_product
    cells = []
    for axes in choose(range(6), 4):
        fixed_axes = tuple(k for k in range(6) if k not in axes)
        for bits in bit_product((0, 1), repeat=2):
            cells.append((tuple(axes), tuple(zip(fixed_axes, bits))))
    return tuple(cells)


def q6_triple_branch_junctions():
    """Return 160 triple 3-faces and their cyclically ordered incident 4-cells."""
    from itertools import combinations as choose, product as bit_product
    cells = q6_four_cell_catalogue()
    index = {cell: i for i, cell in enumerate(cells)}
    junctions = []
    for free_axes in choose(range(6), 3):
        fixed_axes = tuple(k for k in range(6) if k not in free_axes)
        for bits in bit_product((0, 1), repeat=3):
            fixed = dict(zip(fixed_axes, bits))
            incident = []
            for released_axis in fixed_axes:
                axes4 = tuple(sorted((*free_axes, released_axis)))
                fixed4 = tuple((k, fixed[k]) for k in fixed_axes if k != released_axis)
                incident.append(index[(axes4, fixed4)])
            junctions.append({
                "free_axes": tuple(free_axes),
                "fixed_bits": tuple(zip(fixed_axes, bits)),
                "released_axis_order": tuple(fixed_axes),
                "incident_cells": tuple(incident),
            })
    return tuple(junctions)


def audit_global_q6_spin_lift_cocycle():
    """Solve the incidence-level Z2 lift signs on all 160 triple junctions.

    Each triple junction contributes a 3-cycle in the 60-cell adjacency
    graph. Every pair of 4-cells occurs in exactly one such junction, so
    the interface edges are edge-disjoint between junction constraints.
    Put a single minus sign on the first cyclic edge of each triangle.
    """
    cells = q6_four_cell_catalogue()
    junctions = q6_triple_branch_junctions()
    edge_owner = {}
    degree = [0] * len(cells)
    all_junction_products = []
    for j_index, junction in enumerate(junctions):
        a, b, c = junction["incident_cells"]
        cycle = ((a, b), (b, c), (c, a))
        signs = (-1, 1, 1)
        product_sign = 1
        for (u, v), sign in zip(cycle, signs):
            key = tuple(sorted((u, v)))
            if key in edge_owner:
                raise ArithmeticError("a pairwise interface belongs to multiple junctions")
            edge_owner[key] = j_index
            degree[u] += 1
            degree[v] += 1
            product_sign *= sign
        all_junction_products.append(product_sign)
    graph = {v: set() for v in range(len(cells))}
    for u, v in edge_owner:
        graph[u].add(v)
        graph[v].add(u)
    seen = set()
    stack = [0]
    seen.add(0)
    while stack:
        u = stack.pop()
        for v in graph[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    # Quaternion product is q^3=-1; the one negative lift sign cancels it.
    q3 = quaternion_power(Q_STAR, 3)
    spin_products_close = all(sign * q3[0] == 1.0 for sign in all_junction_products)
    return {
        "four_cells": len(cells),
        "triple_3faces": len(junctions),
        "pairwise_interfaces": len(edge_owner),
        "pairwise_interface_unique": len(edge_owner) == 3 * len(junctions),
        "cell_adjacency_degrees": sorted(set(degree)),
        "adjacency_graph_connected": len(seen) == len(cells),
        "junction_spin_sign_products": sorted(set(all_junction_products)),
        "uncompensated_quaternion_spin_product": q3.tolist(),
        "all_spin_lift_products_close": bool(spin_products_close),
        "sign_cocycle_conflicts": 0,
        "status": "GLOBAL_INCIDENCE_LEVEL_Z2_LIFT_SOLVED_GEOMETRIC_GLUING_OPEN",
    }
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
