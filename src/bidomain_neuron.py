"""Finite-graph bidomain coupling for intra-/extracellular potentials.

The two potential fields are phi_i and phi_e; transmembrane voltage is
V_m = phi_i - phi_e. Conductance graphs are supplied independently.
The graph model is a discrete bidomain benchmark, not an Anti-Twin/Mobius
identification and not yet a calibrated neuronal geometry.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def graph_laplacian(
    n_vertices: int,
    edges: tuple[tuple[int, int, float], ...],
) -> np.ndarray:
    """Return the symmetric positive graph Laplacian for conductance edges."""
    if n_vertices < 1:
        raise ValueError("A graph must have at least one vertex.")
    lap = np.zeros((n_vertices, n_vertices), dtype=float)
    seen: set[tuple[int, int]] = set()
    for i, j, conductance in edges:
        if i == j or not (0 <= i < n_vertices and 0 <= j < n_vertices):
            raise ValueError("Invalid graph edge.")
        if conductance <= 0:
            raise ValueError("Conductances must be positive.")
        key = (min(i, j), max(i, j))
        if key in seen:
            raise ValueError("Duplicate graph edge.")
        seen.add(key)
        lap[i, i] += conductance
        lap[j, j] += conductance
        lap[i, j] -= conductance
        lap[j, i] -= conductance
    return lap


@dataclass(frozen=True)
class BidomainStep:
    intracellular_potential: np.ndarray
    extracellular_potential: np.ndarray
    transmembrane_voltage: np.ndarray
    residual_inf: float
    gauge_value: float


class GraphBidomain:
    """Backward-Euler graph bidomain step with an explicit extracellular gauge.

    The finite-volume equations are
      L_i phi_i + beta*(C_m*dV_m/dt + I_ion - I_app) = 0,
      L_e phi_e - beta*(C_m*dV_m/dt + I_ion - I_app) = 0,
      V_m = phi_i - phi_e.
    The common-potential null mode is removed by fixing phi_e[gauge_node]=0.
    """

    def __init__(
        self,
        n_vertices: int,
        intracellular_edges: tuple[tuple[int, int, float], ...],
        extracellular_edges: tuple[tuple[int, int, float], ...],
        capacitance: float | np.ndarray = 1.0,
        beta: float = 1.0,
        gauge_node: int = 0,
    ):
        if not 0 <= gauge_node < n_vertices:
            raise ValueError("Gauge node is outside the graph.")
        if beta <= 0:
            raise ValueError("Membrane surface-to-volume factor beta must be positive.")
        self.n = n_vertices
        self.li = graph_laplacian(n_vertices, intracellular_edges)
        self.le = graph_laplacian(n_vertices, extracellular_edges)
        self.cm = np.broadcast_to(np.asarray(capacitance, dtype=float), (n_vertices,)).copy()
        if np.any(self.cm <= 0):
            raise ValueError("Membrane capacitances must be positive.")
        self.beta = float(beta)
        self.gauge_node = int(gauge_node)

    def step(
        self,
        vm_previous: np.ndarray,
        ionic_current: np.ndarray,
        applied_current: np.ndarray,
        dt: float,
    ) -> BidomainStep:
        """Advance one implicit membrane-potential step.

        Currents and conductances must use one consistent normalized unit system.
        """
        vm_previous = np.asarray(vm_previous, dtype=float)
        ionic_current = np.asarray(ionic_current, dtype=float)
        applied_current = np.asarray(applied_current, dtype=float)
        for name, value in (
            ("vm_previous", vm_previous),
            ("ionic_current", ionic_current),
            ("applied_current", applied_current),
        ):
            if value.shape != (self.n,) or not np.all(np.isfinite(value)):
                raise ValueError(f"{name} must be a finite vector of length n_vertices.")
        if dt <= 0:
            raise ValueError("Time step must be positive.")

        d = np.diag(self.beta * self.cm / dt)
        zero = np.zeros_like(d)
        matrix = np.block([
            [self.li + d, -d],
            [-d, self.le + d],
        ])
        source = self.beta * (ionic_current - applied_current)
        rhs = np.concatenate((d @ vm_previous - source, -d @ vm_previous + source))

        # Fix one extracellular potential to zero to remove the common-mode gauge.
        gauge_index = self.n + self.gauge_node
        constraint = np.zeros(2 * self.n)
        constraint[gauge_index] = 1.0
        augmented = np.zeros((2 * self.n + 1, 2 * self.n + 1))
        augmented[:-1, :-1] = matrix
        augmented[:-1, -1] = constraint
        augmented[-1, :-1] = constraint
        augmented_rhs = np.concatenate((rhs, [0.0]))
        solution = np.linalg.solve(augmented, augmented_rhs)[:-1]

        phi_i = solution[:self.n]
        phi_e = solution[self.n:]
        vm = phi_i - phi_e
        residual = matrix @ solution - rhs
        return BidomainStep(
            intracellular_potential=phi_i,
            extracellular_potential=phi_e,
            transmembrane_voltage=vm,
            residual_inf=float(np.linalg.norm(residual, ord=np.inf)),
            gauge_value=float(phi_e[self.gauge_node]),
        )
