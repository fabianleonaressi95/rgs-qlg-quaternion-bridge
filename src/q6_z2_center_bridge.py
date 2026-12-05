"""Exact Z2-centre embedding of Q6 Edwards–Anderson bond frustration.

This module is an algebraic bridge only: it embeds the signs of quenched EA
bonds as centre-valued SU(2) links. It does not identify the EA thermal model
with dynamical SU(2) Yang–Mills theory and does not establish confinement.
"""
from __future__ import annotations

import numpy as np


def _validated_data(edges, faces, couplings):
    e = np.asarray(edges, dtype=np.int64)
    f = np.asarray(faces, dtype=np.int64)
    j = np.asarray(couplings, dtype=float)
    if e.ndim != 2 or e.shape[1] != 2:
        raise ValueError("edges must have shape (M, 2)")
    if f.ndim != 2 or f.shape[1] != 4:
        raise ValueError("faces must have shape (P, 4)")
    if j.shape != (len(e),) or not np.all(np.isfinite(j)):
        raise ValueError("couplings must be finite with one value per edge")
    if np.any(j == 0):
        raise ValueError("zero bonds have no Z2 sign and are not supported")
    if len(e) and np.any(e[:, 0] == e[:, 1]):
        raise ValueError("self-loops are not supported")
    edge_index = {}
    for k, (u, v) in enumerate(e):
        key = tuple(sorted((int(u), int(v))))
        if key in edge_index:
            raise ValueError("duplicate undirected edge")
        edge_index[key] = k
    if len(f) and (np.min(f) < 0 or np.max(f) >= (int(np.max(e)) + 1 if len(e) else 0)):
        raise ValueError("face vertex outside edge vertex range")
    return e, f, j, edge_index


def center_link_signs(edges, couplings) -> np.ndarray:
    """Return z_e=sign(J_e) in the canonical edge orientation."""
    e = np.asarray(edges, dtype=np.int64)
    j = np.asarray(couplings, dtype=float)
    if e.ndim != 2 or e.shape[1] != 2 or j.shape != (len(e),):
        raise ValueError("expected edges (M,2) and one coupling per edge")
    if not np.all(np.isfinite(j)) or np.any(j == 0):
        raise ValueError("couplings must be finite and nonzero")
    return np.sign(j).astype(np.int8)


def plaquette_center_flux(edges, faces, couplings) -> np.ndarray:
    """Compute F_p=product_boundary sign(J_e) for each ordered square."""
    e, f, j, edge_index = _validated_data(edges, faces, couplings)
    signs = np.sign(j).astype(np.int8)
    flux = np.ones(len(f), dtype=np.int8)
    for p, (a, b, c, d) in enumerate(f):
        for u, v in ((a, b), (b, c), (c, d), (d, a)):
            key = tuple(sorted((int(u), int(v))))
            if key not in edge_index:
                raise ValueError(f"face boundary edge {key} is absent")
            flux[p] *= signs[edge_index[key]]
    return flux


def gauge_transform_center_links(edges, couplings, vertex_signs) -> np.ndarray:
    """Apply z_uv -> eps_u z_uv eps_v; return transformed bond signs."""
    e = np.asarray(edges, dtype=np.int64)
    z = center_link_signs(e, couplings)
    eps = np.asarray(vertex_signs, dtype=np.int8)
    n = int(np.max(e)) + 1 if len(e) else len(eps)
    if eps.shape != (n,) or not np.all(np.isin(eps, (-1, 1))):
        raise ValueError(f"vertex_signs must be +/-1 with length {n}")
    return (z * eps[e[:, 0]] * eps[e[:, 1]]).astype(np.int8)


def center_su2_plaquette_traces(edges, faces, couplings) -> np.ndarray:
    """Return normalized SU(2) traces 1/2 Re Tr(U_p) for U_e=sign(J_e) I."""
    return plaquette_center_flux(edges, faces, couplings).astype(float)


def center_wilson_action(edges, faces, couplings, beta: float = 1.0) -> float:
    """Evaluate beta sum_p (1 - 1/2 Re Tr U_p) on centre-valued links."""
    beta = float(beta)
    if not np.isfinite(beta) or beta < 0:
        raise ValueError("beta must be finite and non-negative")
    flux = plaquette_center_flux(edges, faces, couplings)
    return float(beta * np.sum(1.0 - flux.astype(float)))
