"""Exact two-sheet Kathara -> T224 -> collar chain construction.

Compose the non-degenerate Gate-D map K_Kathara -> Q6^(2) with the
T224 subdivision map Q6^(2) -> D_- union_{J(6,3)} D_+. Then take the
cellular product with I=[0,1]. The shared 90 equatorial diagonals remain
single generators in the T224 pushout and acquire prism cells in D x I.

This is a finite combinatorial chain construction, not a Lorentzian
4-manifold, a physical PSU identification, or a solution of field equations.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import product
import numpy as np

from src.kathara_cellular_complex import audit_kathara_cellular_complex
from src.kathara_q6_nondegenerate_chain_map import (
    audit_nondegenerate_kathara_q6_chain_map,
)
from src.q6_complex import build_q6_complex


def _zeros(m, n):
    return np.zeros((m, n), dtype=np.int64)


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
    """Return D1,D2,D3 for C_*(base) tensor C_*([0,1]).

    Ordering in degree n: bottom C_n, top C_n, prism C_(n-1).
    """
    b1 = np.asarray(b1, dtype=np.int64)
    b2 = np.asarray(b2, dtype=np.int64)
    n0, n1 = b1.shape
    _, n2 = b2.shape
    i0 = np.eye(n0, dtype=np.int64)
    i1 = np.eye(n1, dtype=np.int64)
    i2 = np.eye(n2, dtype=np.int64)
    z01, z12, z02 = _zeros(n0, n1), _zeros(n1, n2), _zeros(n0, n2)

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


def _rank_mod_prime(matrix, prime=1_000_003):
    a = np.asarray(matrix, dtype=np.int64).copy() % prime
    rows, cols = a.shape
    rank = 0
    for col in range(cols):
        pivot = next((r for r in range(rank, rows) if a[r, col] % prime), None)
        if pivot is None:
            continue
        a[[rank, pivot]] = a[[pivot, rank]]
        inv = pow(int(a[rank, col]), -1, prime)
        a[rank] = (a[rank] * inv) % prime
        for r in range(rows):
            if r != rank and a[r, col]:
                a[r] = (a[r] - int(a[r, col]) * a[rank]) % prime
        rank += 1
        if rank == rows:
            break
    return rank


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


def _build_t224_subdivision(q6):
    """Build D=T224 and its integral subdivision map S:Q6^(2)->D.

    Original edges are retained, and every crossing square is replaced by
    the lower/upper triangles sharing its weight-three diagonal.
    """
    original_edges = tuple(q6.edges)
    original_faces = tuple(q6.faces)
    diagonals = []
    face_specs = []
    crossing_count = 0

    for face_id, face in enumerate(original_faces):
        weights = tuple(int(v).bit_count() for v in face)
        if max(weights) <= 3 or min(weights) >= 3:
            face_specs.append((face_id, (face,)))
        else:
            if weights != (2, 3, 4, 3):
                raise AssertionError("unexpected Q6 throat-crossing square ordering")
            lower = (face[0], face[1], face[3])
            upper = (face[1], face[2], face[3])
            diagonal = tuple(sorted((face[1], face[3])))
            diagonals.append(diagonal)
            face_specs.append((face_id, (lower, upper)))
            crossing_count += 1

    interface_edges = tuple(sorted(set(diagonals)))
    if len(interface_edges) != 90 or crossing_count != 90:
        raise AssertionError("T224 must have exactly 90 shared equatorial diagonals")

    edges = tuple(sorted(set(original_edges) | set(interface_edges)))
    edge_index = {edge: i for i, edge in enumerate(edges)}
    faces = []
    subdivision_columns = [[] for _ in original_faces]
    interface_vertices = {v for v in q6.vertices if int(v).bit_count() == 3}

    for original_face_id, pieces in face_specs:
        for piece in pieces:
            new_face_id = len(faces)
            faces.append(tuple(piece))
            subdivision_columns[original_face_id].append(new_face_id)

    b1 = _zeros(len(q6.vertices), len(edges))
    for j, (u, v) in enumerate(edges):
        b1[u, j], b1[v, j] = -1, 1

    b2 = _zeros(len(edges), len(faces))
    for face_id, face in enumerate(faces):
        for u, v in zip(face, face[1:] + face[:1]):
            edge = (min(u, v), max(u, v))
            b2[edge_index[edge], face_id] += 1 if u < v else -1

    s0 = np.eye(len(q6.vertices), dtype=np.int64)
    s1 = _zeros(len(edges), len(original_edges))
    for j, edge in enumerate(original_edges):
        s1[edge_index[edge], j] = 1
    s2 = _zeros(len(faces), len(original_faces))
    for old_face, new_faces in enumerate(subdivision_columns):
        for new_face in new_faces:
            s2[new_face, old_face] = 1

    degree = {v: 0 for v in interface_vertices}
    for u, v in interface_edges:
        degree[u] += 1
        degree[v] += 1
    if len(interface_vertices) != 20 or set(degree.values()) != {9}:
        raise AssertionError("T224 interface is not the 9-regular J(6,3) graph")
    if len(faces) != 330 or len(edges) != 282:
        raise AssertionError("T224 target cell counts are incorrect")

    if not np.array_equal(b1 @ s1, s0 @ q6.boundary_1.astype(np.int64)):
        raise AssertionError("T224 subdivision fails in degree one")
    if not np.array_equal(b2 @ s2, s1 @ q6.boundary_2.astype(np.int64)):
        raise AssertionError("T224 subdivision fails in degree two")

    # Each original square maps to one distinct cell or to its own two
    # triangles, so S2 is injective over every field.
    supports = [set(np.flatnonzero(s2[:, j])) for j in range(s2.shape[1])]
    if any(not support for support in supports):
        raise AssertionError("a Q6 square has no T224 subdivision image")
    if any(supports[i] & supports[j] for i in range(len(supports))
           for j in range(i + 1, len(supports))):
        raise AssertionError("T224 subdivision face supports overlap")

    return {
        "edges": edges,
        "faces": tuple(faces),
        "boundary_1": b1,
        "boundary_2": b2,
        "S0": s0,
        "S1": s1,
        "S2": s2,
        "interface_vertices": tuple(sorted(interface_vertices)),
        "interface_edges": interface_edges,
        "interface_degree_min": min(degree.values()),
        "interface_degree_max": max(degree.values()),
    }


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
    interface_vertex_count: int
    interface_edge_count: int
    interface_degree_min: int
    interface_degree_max: int
    composite_face_rank_mod_prime: int
    source_face_count: int
    status: str


def audit_two_sheet_throat_cylinder() -> TwoSheetThroatCylinderAudit:
    source = audit_kathara_cellular_complex()
    q6 = build_q6_complex()
    gate_d = audit_nondegenerate_kathara_q6_chain_map()
    target = _build_t224_subdivision(q6)

    # Compose Gate D with the T224 subdivision map. The common J(6,3)
    # diagonals remain shared generators in the pushout target.
    r0 = target["S0"] @ np.asarray(gate_d.R0, dtype=np.int64)
    r1 = target["S1"] @ np.asarray(gate_d.R1, dtype=np.int64)
    r2 = target["S2"] @ np.asarray(gate_d.R2, dtype=np.int64)
    target_b1, target_b2 = target["boundary_1"], target["boundary_2"]

    if not np.array_equal(target_b1 @ r1, r0 @ np.asarray(source.b1, dtype=np.int64)):
        raise AssertionError("composite Kathara -> T224 chain identity failed in degree one")
    if not np.array_equal(target_b2 @ r2, r1 @ np.asarray(source.b2, dtype=np.int64)):
        raise AssertionError("composite Kathara -> T224 chain identity failed in degree two")

    face_rank = _rank_mod_prime(r2)
    if face_rank != len(source.faces):
        raise AssertionError("composite face lift lost rank")

    s1, s2, s3 = _product_cylinder_boundaries(source.b1, source.b2)
    t1, t2, t3 = _product_cylinder_boundaries(target_b1, target_b2)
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

    g0, g1, g2, g3 = _product_map(r0, r1, r2)
    maps = (g0, g1, g2, g3)
    chain_ok = tuple(
        np.array_equal(target_d[n-1] @ maps[n], maps[n-1] @ source_d[n-1])
        for n in (1, 2, 3)
    )
    if not all(chain_ok):
        raise AssertionError("product chain map identities failed")

    relative_ok = (
        np.array_equal(target_b1 @ r1, r0 @ np.asarray(source.b1, dtype=np.int64)),
        np.array_equal(target_b2 @ r2, r1 @ np.asarray(source.b2, dtype=np.int64)),
    )
    if not all(relative_ok):
        raise AssertionError("relative prism chain map identities failed")

    source_connected = _connected(len(source.vertices), source.edges)
    target_connected = _connected(len(q6.vertices), target["edges"])
    h1_relative_iso = (
        source_connected and target_connected
        and np.all(np.sum(r0, axis=0) == 1)
        and np.all(np.sum(r0, axis=1) <= 1)
    )
    if not h1_relative_iso:
        raise AssertionError("relative interval generator is not certified")

    return TwoSheetThroatCylinderAudit(
        source_dimensions=(24, 54, 41, 10),
        target_dimensions=(128, 628, 942, 330),
        source_boundary_squared_zero=source_sq,
        target_boundary_squared_zero=target_sq,
        chain_map_identities=chain_ok,
        relative_chain_map_identities=relative_ok,
        source_connected=source_connected,
        target_connected=target_connected,
        relative_h1_isomorphism=h1_relative_iso,
        interface_vertex_count=len(target["interface_vertices"]),
        interface_edge_count=len(target["interface_edges"]),
        interface_degree_min=target["interface_degree_min"],
        interface_degree_max=target["interface_degree_max"],
        composite_face_rank_mod_prime=face_rank,
        source_face_count=len(source.faces),
        status=(
            "EXACT FINITE TWO-SHEET T224 COLLAR; shared J(6,3) interface retained; "
            "relative H1 interval isomorphism; not a Lorentzian 4-manifold and "
            "not a physical PSU solution."
        ),
    )
