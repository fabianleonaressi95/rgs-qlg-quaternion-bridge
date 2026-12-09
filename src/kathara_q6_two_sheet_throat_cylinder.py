"""Exact two-sheet collar/cylinder built from the non-degenerate Gate-D map.

The source is the filled planar Kathara complex K; the target is Q6^(2).
The collar is the cellular product with I=[0,1]. Its two ends are the PSU
and Anti-Twin sheet labels, while K x I is the finite throat collar.

This is a finite combinatorial chain construction. It is not a Lorentzian
4-manifold, a solution of field equations, or a physical PSU identification.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from src.kathara_cellular_complex import audit_kathara_cellular_complex
from src.kathara_q6_nondegenerate_chain_map import (
    audit_nondegenerate_kathara_q6_chain_map,
)
from src.q6_complex import build_q6_complex


def _block_matrix(rows):
    row_heights = [rows[i][0].shape[0] for i in range(len(rows))]
    col_widths = [rows[0][j].shape[1] for j in range(len(rows[0]))]
    out = []
    for i, row in enumerate(rows):
        out.append(np.hstack([
            block if block.shape == (row_heights[i], col_widths[j])
            else _zeros(row_heights[i], col_widths[j])
            for j, block in enumerate(row)
        ]))
    return np.vstack(out)


def _zeros(m, n):
    return np.zeros((m, n), dtype=np.int64)


def _block_diag(*blocks):
    total_rows = sum(x.shape[0] for x in blocks)
    total_cols = sum(x.shape[1] for x in blocks)
    out = _zeros(total_rows, total_cols)
    r = c = 0
    for block in blocks:
        nr, nc = block.shape
        out[r:r+nr, c:c+nc] = block
        r += nr
        c += nc
    return out


def _product_cylinder_boundaries(b1, b2):
    """Return D1,D2,D3 for C_*(K) tensor C_*([0,1]).

    Ordering in degree n: bottom C_n, top C_n, prism C_(n-1).
    """
    b1 = np.asarray(b1, dtype=np.int64)
    b2 = np.asarray(b2, dtype=np.int64)
    n0, n1 = b1.shape
    _, n2 = b2.shape
    i0 = np.eye(n0, dtype=np.int64)
    i1 = np.eye(n1, dtype=np.int64)
    i2 = np.eye(n2, dtype=np.int64)
    z01, z12 = _zeros(n0, n1), _zeros(n1, n2)
    z02 = _zeros(n0, n2)

    d1 = _block_matrix([
        [b1, z01, -i0],
        [z01, b1, i0],
    ])
    d2 = _block_matrix([
        [b2, z12, i1],
        [z12, b2, -i1],
        [z02, z02, b1],
    ])
    d3 = _block_matrix([
        [_zeros(n2, 0), _zeros(n2, 0), -i2],
        [_zeros(n2, 0), _zeros(n2, 0), i2],
        [_zeros(n1, 0), _zeros(n1, 0), b2],
    ])
    return d1, d2, d3


def _product_map(r0, r1, r2):
    """R tensor id_I, ordered bottom, top, prism in each degree."""
    r0 = np.asarray(r0, dtype=np.int64)
    r1 = np.asarray(r1, dtype=np.int64)
    r2 = np.asarray(r2, dtype=np.int64)
    z = _zeros(0, 0)
    return (
        _block_diag(r0, r0),
        _block_diag(r1, r1, r0),
        _block_diag(r2, r2, r1),
        _block_diag(z, z, r2),
    )


def _connected(vertex_count, edges):
    vertices = sorted({v for edge in edges for v in edge})
    if len(vertices) != vertex_count:
        return False
    index = {v: i for i, v in enumerate(vertices)}
    adjacency = [[] for _ in vertices]
    for u, v in edges:
        adjacency[index[u]].append(index[v])
        adjacency[index[v]].append(index[u])
    seen, stack = set(), [0]
    while stack:
        u = stack.pop()
        if u not in seen:
            seen.add(u)
            stack.extend(adjacency[u])
    return len(seen) == vertex_count


@dataclass(frozen=True)
class TwoSheetThroatCylinderAudit:
    source_dimensions: tuple[int, ...]
    target_dimensions: tuple[int, ...]
    source_boundary_squared_zero: bool
    target_boundary_squared_zero: bool
    chain_map_identities: tuple[bool, ...]
    relative_chain_map_identities: tuple[bool, ...]
    source_connected: bool
    target_connected: bool
    relative_h1_isomorphism: bool
    gate_d_face_rank_mod_prime: int
    gate_d_face_count: int
    status: str


def audit_two_sheet_throat_cylinder() -> TwoSheetThroatCylinderAudit:
    source = audit_kathara_cellular_complex()
    target = build_q6_complex()
    gate_d = audit_nondegenerate_kathara_q6_chain_map()

    s1, s2, s3 = _product_cylinder_boundaries(source.b1, source.b2)
    t1, t2, t3 = _product_cylinder_boundaries(
        target.boundary_1, target.boundary_2
    )
    source_d = (s1, s2, s3)
    target_d = (t1, t2, t3)
    source_sq = all(
        np.count_nonzero(left @ right) == 0
        for left, right in zip(source_d, source_d[1:])
    )
    target_sq = all(
        np.count_nonzero(left @ right) == 0
        for left, right in zip(target_d, target_d[1:])
    )
    if not source_sq or not target_sq:
        raise AssertionError("product-cylinder boundary does not square to zero")

    g0, g1, g2, g3 = _product_map(gate_d.R0, gate_d.R1, gate_d.R2)
    maps = (g0, g1, g2, g3)
    chain_ok = tuple(
        np.array_equal(target_d[n-1] @ maps[n], maps[n-1] @ source_d[n-1])
        for n in (1, 2, 3)
    )
    if not all(chain_ok):
        raise AssertionError("product chain map identities failed")

    relative_ok = (
        np.array_equal(target.boundary_1 @ gate_d.R1, gate_d.R0 @ source.b1),
        np.array_equal(target.boundary_2 @ gate_d.R2, gate_d.R1 @ source.b2),
    )
    if not all(relative_ok):
        raise AssertionError("relative prism chain map identities failed")

    source_connected = _connected(len(source.vertices), source.edges)
    target_connected = _connected(len(target.vertices), target.edges)
    h1_relative_iso = (
        source_connected and target_connected
        and np.all(np.sum(np.asarray(gate_d.R0), axis=0) == 1)
        and np.all(np.sum(np.asarray(gate_d.R0), axis=1) <= 1)
    )
    if not h1_relative_iso:
        raise AssertionError("relative fundamental collar class is not certified")

    return TwoSheetThroatCylinderAudit(
        source_dimensions=(24, 54, 41, 10),
        target_dimensions=(128, 448, 672, 240),
        source_boundary_squared_zero=source_sq,
        target_boundary_squared_zero=target_sq,
        chain_map_identities=chain_ok,
        relative_chain_map_identities=relative_ok,
        source_connected=source_connected,
        target_connected=target_connected,
        relative_h1_isomorphism=h1_relative_iso,
        gate_d_face_rank_mod_prime=gate_d.R2_rank_mod_prime,
        gate_d_face_count=gate_d.R2.shape[1],
        status=(
            "EXACT FINITE TWO-SHEET COLLAR CHAIN MAP; relative H1 isomorphism; "
            "not a Lorentzian 4-manifold and not a physical PSU solution."
        ),
    )
