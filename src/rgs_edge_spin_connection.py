"""Sample the QLG Levi-Civita spin connection along an oriented embedded graph.

The graph supplies combinatorics and spatial coordinates. A caller supplies a
differentiable coframe-jet field on each sheet. This module evaluates the
existing local Levi-Civita kernel at edge midpoints; it does not infer a
coframe, interpolate one, or replace an independent Einstein-Cartan or
teleparallel connection.
"""
from __future__ import annotations

import numpy as np

from src.rgs_spin_connection import levi_civita_spin_connection


def sample_edge_levi_civita_connections(
    positions,
    edges,
    coframe_jet,
    *,
    time_coordinate=0.0,
    tolerance=1e-10,
):
    """Return Lorentz-lowered LC connection samples at graph-edge midpoints.

    Parameters
    ----------
    positions:
        Finite spatial coordinates with shape (N,3).
    edges:
        Oriented endpoint pairs with shape (E,2), integer indices into
        positions. The orientation determines the displacement used later
        for link integration.
    coframe_jet:
        Callable coframe_jet(sheet, point4) -> (coframe, derivatives), where
        coframe[a,mu]=e^a_mu and derivatives[a,nu,mu]=partial_mu e^a_nu.
        It is called independently for sheet 0 and sheet 1.
    time_coordinate:
        Coordinate time at which the spatial edge midpoint is sampled.
    tolerance:
        Positive finite tolerance forwarded to the local LC audit.

    Returns
    -------
    Dictionary with omega_lower of shape (2,E,4,4,4), midpoint coordinates,
    and per-sample residuals. The coordinate index convention matches
    rgs_spin_connection.omega_lower and the Q6 Dirac link adapter.
    """
    x = np.asarray(positions, dtype=float)
    edge_array = np.asarray(edges)
    if x.ndim != 2 or x.shape[1] != 3 or not np.all(np.isfinite(x)):
        raise ValueError("positions must be a finite array with shape (N,3)")
    if edge_array.ndim != 2 or edge_array.shape[1] != 2 or edge_array.size == 0:
        raise ValueError("edges must be a nonempty integer array with shape (E,2)")
    if not np.issubdtype(edge_array.dtype, np.integer):
        raise ValueError("edges must contain integer vertex indices")
    if np.any(edge_array < 0) or np.any(edge_array >= len(x)):
        raise ValueError("edge endpoint index is out of range")
    if np.any(edge_array[:, 0] == edge_array[:, 1]):
        raise ValueError("self-edges are not allowed")
    if not callable(coframe_jet):
        raise ValueError("coframe_jet must be callable")
    if not np.isfinite(time_coordinate):
        raise ValueError("time_coordinate must be finite")
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be positive and finite")

    n_edges = len(edge_array)
    midpoints = np.empty((n_edges, 4), dtype=float)
    omega = np.empty((2, n_edges, 4, 4, 4), dtype=float)
    residuals = np.empty((2, n_edges, 3), dtype=float)

    for e, (i, j) in enumerate(edge_array):
        midpoint = 0.5 * (x[i] + x[j])
        point4 = np.array([time_coordinate, *midpoint], dtype=float)
        midpoints[e] = point4
        for sheet in range(2):
            jet = coframe_jet(sheet, point4.copy())
            if not isinstance(jet, (tuple, list)) or len(jet) != 2:
                raise ValueError("coframe_jet must return (coframe, coframe_derivatives)")
            result = levi_civita_spin_connection(
                jet[0], jet[1], tolerance=tolerance
            )
            if not result["passed"]:
                raise ArithmeticError(
                    f"Levi-Civita coframe-jet audit failed on sheet {sheet}, edge {e}"
                )
            omega[sheet, e] = result["omega_lower"]
            residuals[sheet, e] = (
                result["antisymmetry_residual"],
                result["tetrad_postulate_residual"],
                result["torsion_free_residual"],
            )

    return {
        "omega_lower": omega,
        "midpoints": midpoints,
        "edge_displacements": x[edge_array[:, 1]] - x[edge_array[:, 0]],
        "residuals": residuals,
        "sheet_count": 2,
        "edge_count": int(n_edges),
        "sampling": "spatial edge midpoint; local first coframe jet",
        "connection_kind": "torsion-free Levi-Civita",
        "epistemic_scope": (
            "Derived from caller-supplied differentiable coframe jets. "
            "No coframe interpolation, independent Einstein-Cartan equation, "
            "or teleparallel inertial connection is supplied."
        ),
    }
