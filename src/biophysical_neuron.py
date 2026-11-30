"""Multicompartment conductance-based neuron benchmark.

Units:
- voltage: mV
- time: ms
- capacitance: uF/cm^2 (scaled by compartment area)
- conductance density: mS/cm^2
- current density: uA/cm^2

This is a finite-volume cable/HH benchmark, not a detailed molecular model.
The anatomical morphology is a tree. Q6 is audited separately; no arbitrary
bijection between Q6 vertices and anatomical compartments is imposed.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np


@dataclass(frozen=True)
class Compartment:
    name: str
    kind: str
    area: float = 1.0
    cm: float = 1.0
    g_na: float = 120.0
    g_k: float = 36.0
    g_l: float = 0.3
    g_ca: float = 0.0

    def __post_init__(self) -> None:
        if not self.name or self.area <= 0 or self.cm <= 0:
            raise ValueError("Compartment name, area and capacitance must be positive.")
        if min(self.g_na, self.g_k, self.g_l, self.g_ca) < 0:
            raise ValueError("Channel conductances cannot be negative.")


@dataclass(frozen=True)
class Morphology:
    compartments: tuple[Compartment, ...]
    edges: tuple[tuple[int, int, float], ...]

    def __post_init__(self) -> None:
        n = len(self.compartments)
        if n == 0:
            raise ValueError("A morphology must contain at least one compartment.")
        seen: set[tuple[int, int]] = set()
        for i, j, conductance in self.edges:
            if i == j or not (0 <= i < n and 0 <= j < n):
                raise ValueError("Cable edges must join two distinct valid compartments.")
            if conductance <= 0:
                raise ValueError("Axial conductances must be positive.")
            key = (min(i, j), max(i, j))
            if key in seen:
                raise ValueError("Duplicate cable edge.")
            seen.add(key)
        # A neuron morphology is a connected tree in this first benchmark.
        adjacency = [[] for _ in range(n)]
        for i, j, _ in self.edges:
            adjacency[i].append(j)
            adjacency[j].append(i)
        reached = {0}
        stack = [0]
        while stack:
            u = stack.pop()
            for v in adjacency[u]:
                if v not in reached:
                    reached.add(v)
                    stack.append(v)
        if len(reached) != n:
            raise ValueError("Morphology graph must be connected.")
        if len(self.edges) != n - 1:
            raise ValueError("Morphology graph must be a tree (|E|=|V|-1).")


@dataclass(frozen=True)
class SynapticEvent:
    time_ms: float
    compartment: int
    receptor: str
    conductance: float

    def __post_init__(self) -> None:
        if self.time_ms < 0 or self.compartment < 0 or self.conductance < 0:
            raise ValueError("Invalid synaptic event.")
        if self.receptor not in {"AMPA", "NMDA", "GABA"}:
            raise ValueError("Receptor must be AMPA, NMDA or GABA.")


def make_reference_morphology() -> Morphology:
    """Return a small, explicit dendrite–soma–myelinated-axon tree.

    This is a benchmark morphology, not a reconstruction of a particular cell.
    Myelinated internodes have reduced capacitance and leak; nodes are active.
    """
    C = Compartment
    compartments = (
        C("basal_left_distal", "dendrite", g_na=18, g_k=8, g_l=0.15, g_ca=1.2),
        C("basal_left_proximal", "dendrite", g_na=25, g_k=10, g_l=0.18, g_ca=1.5),
        C("basal_right_distal", "dendrite", g_na=18, g_k=8, g_l=0.15, g_ca=1.2),
        C("basal_right_proximal", "dendrite", g_na=25, g_k=10, g_l=0.18, g_ca=1.5),
        C("apical_distal", "dendrite", g_na=18, g_k=8, g_l=0.15, g_ca=1.8),
        C("apical_proximal", "dendrite", g_na=28, g_k=12, g_l=0.2, g_ca=2.0),
        C("soma", "soma", area=2.0, g_ca=1.0),
        C("axon_initial_segment", "axon_initial", area=0.35, g_na=240, g_k=30, g_l=0.25),
        C("ranvier_1", "node", area=0.12, cm=0.7, g_na=300, g_k=45, g_l=0.2),
        C("myelin_1", "internode", area=0.5, cm=0.04, g_na=0.02, g_k=0.02, g_l=0.005),
        C("ranvier_2", "node", area=0.12, cm=0.7, g_na=300, g_k=45, g_l=0.2),
        C("myelin_2", "internode", area=0.5, cm=0.04, g_na=0.02, g_k=0.02, g_l=0.005),
        C("ranvier_3", "node", area=0.12, cm=0.7, g_na=300, g_k=45, g_l=0.2),
    )
    edges = (
        (0, 1, 1.8), (1, 6, 2.4),
        (2, 3, 1.8), (3, 6, 2.4),
        (4, 5, 1.5), (5, 6, 2.0),
        (6, 7, 5.0), (7, 8, 8.0), (8, 9, 2.0),
        (9, 10, 2.0), (10, 11, 2.0), (11, 12, 2.0),
    )
    return Morphology(compartments, edges)


def _expit(x: np.ndarray | float) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -60.0, 60.0)))


def _vtrap(x: np.ndarray, scale: float) -> np.ndarray:
    """Stable x/(1-exp(-x/scale))."""
    y = x / scale
    out = np.empty_like(x, dtype=float)
    small = np.abs(y) < 1e-6
    out[small] = scale * (1.0 + y[small] / 2.0)
    out[~small] = x[~small] / (-np.expm1(-y[~small]))
    return out


def hh_rates(v: np.ndarray) -> tuple[np.ndarray, ...]:
    """Classic Hodgkin–Huxley alpha/beta rates, voltage in mV."""
    am = 0.1 * _vtrap(v + 40.0, 10.0)
    bm = 4.0 * np.exp(np.clip(-(v + 65.0) / 18.0, -60, 60))
    ah = 0.07 * np.exp(np.clip(-(v + 65.0) / 20.0, -60, 60))
    bh = _expit((v + 35.0) / 10.0)
    an = 0.01 * _vtrap(v + 55.0, 10.0)
    bn = 0.125 * np.exp(np.clip(-(v + 65.0) / 80.0, -60, 60))
    return am, bm, ah, bh, an, bn


def stdp_delta(
    delta_t_ms: float,
    a_plus: float = 0.01,
    a_minus: float = 0.012,
    tau_plus_ms: float = 20.0,
    tau_minus_ms: float = 20.0,
) -> float:
    """Pair-based STDP increment; delta_t = t_post - t_pre."""
    if min(a_plus, a_minus, tau_plus_ms, tau_minus_ms) < 0:
        raise ValueError("STDP amplitudes and time constants must be non-negative.")
    if delta_t_ms > 0:
        return float(a_plus * np.exp(-delta_t_ms / tau_plus_ms))
    if delta_t_ms < 0:
        return float(-a_minus * np.exp(delta_t_ms / tau_minus_ms))
    return 0.0


class MulticompartmentNeuron:
    """Explicit conductance-based cable model with HH gates and synapses."""

    def __init__(self, morphology: Morphology | None = None):
        self.morphology = morphology or make_reference_morphology()
        self.n = len(self.morphology.compartments)
        self.area = np.array([c.area for c in self.morphology.compartments], dtype=float)
        self.cm = np.array([c.cm * c.area for c in self.morphology.compartments])
        self.gna = np.array([c.g_na * c.area for c in self.morphology.compartments])
        self.gk = np.array([c.g_k * c.area for c in self.morphology.compartments])
        self.gl = np.array([c.g_l * c.area for c in self.morphology.compartments])
        self.gca = np.array([c.g_ca * c.area for c in self.morphology.compartments])
        self.axial = np.zeros((self.n, self.n), dtype=float)
        for i, j, g in self.morphology.edges:
            self.axial[i, j] = self.axial[j, i] = g
        self.axial_laplacian = np.diag(self.axial.sum(axis=1)) - self.axial
        self.v = np.full(self.n, -65.0)
        am, bm, ah, bh, an, bn = hh_rates(self.v)
        self.m = am / (am + bm)
        self.h = ah / (ah + bh)
        self.n_gate = an / (an + bn)
        self.p_ca = _expit((self.v + 20.0) / 6.0)
        self.ca = np.full(self.n, 0.05)  # intracellular calcium, uM (phenomenological)
        self.g_ampa = np.zeros(self.n)
        self.g_nmda = np.zeros(self.n)
        self.g_gaba = np.zeros(self.n)
        self.spike_times_ms: list[float] = []

    def _currents(self, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        ena, ek, el, eca = 50.0, -77.0, -54.4, 120.0
        ina = self.gna * self.m**3 * self.h * (v - ena)
        ik = self.gk * self.n_gate**4 * (v - ek)
        il = self.gl * (v - el)
        ica = self.gca * self.p_ca**2 * (v - eca)
        # Magnesium block for NMDA; GABA reversal is a conventional benchmark value.
        nmda_block = 1.0 / (1.0 + 0.28 * np.exp(np.clip(-0.062 * v, -40, 40)))
        isyn = (
            self.g_ampa * (v - 0.0)
            + self.g_nmda * nmda_block * (v - 0.0)
            + self.g_gaba * (v + 75.0)
        )
        return ina + ik + il + ica + isyn, ica

    def _gate_step(self, dt: float) -> None:
        am, bm, ah, bh, an, bn = hh_rates(self.v)
        self.m += dt * (am * (1.0 - self.m) - bm * self.m)
        self.h += dt * (ah * (1.0 - self.h) - bh * self.h)
        self.n_gate += dt * (an * (1.0 - self.n_gate) - bn * self.n_gate)
        p_inf = _expit((self.v + 20.0) / 6.0)
        self.p_ca += dt * (p_inf - self.p_ca) / 5.0
        for gate in (self.m, self.h, self.n_gate, self.p_ca):
            np.clip(gate, 0.0, 1.0, out=gate)

    def simulate(
        self,
        duration_ms: float,
        dt_ms: float = 0.01,
        injected_current: Iterable[tuple[float, float, int, float]] = (),
        synaptic_events: Iterable[SynapticEvent] = (),
    ) -> dict[str, np.ndarray]:
        """Run forward Euler integration.

        injected_current entries are (start_ms, stop_ms, compartment, amplitude)
        in uA/cm^2. The public tuple format is validated at runtime.
        Synaptic conductance increments are in mS/cm^2.
        """
        if duration_ms <= 0 or dt_ms <= 0 or dt_ms > 0.02:
            raise ValueError("Require duration>0 and 0<dt<=0.02 ms for this explicit solver.")
        n_steps = int(np.ceil(duration_ms / dt_ms))
        times = np.arange(n_steps + 1, dtype=float) * dt_ms
        voltage = np.empty((n_steps + 1, self.n), dtype=float)
        calcium = np.empty_like(voltage)
        voltage[0] = self.v
        calcium[0] = self.ca

        pulses = list(injected_current)
        for pulse in pulses:
            if len(pulse) != 4:
                raise ValueError("Current pulse must be (start, stop, compartment, amplitude).")
            start, stop, idx, amp = pulse
            if not (0 <= start < stop and 0 <= idx < self.n):
                raise ValueError("Invalid injected-current pulse.")
        events = sorted(list(synaptic_events), key=lambda e: e.time_ms)
        if any(e.compartment >= self.n for e in events):
            raise ValueError("Synaptic event compartment is outside the morphology.")
        event_index = 0
        previous_v = self.v.copy()
        for k in range(n_steps):
            t = times[k]
            while event_index < len(events) and events[event_index].time_ms <= t + 1e-12:
                event = events[event_index]
                target = getattr(self, f"g_{event.receptor.lower()}")
                target[event.compartment] += event.conductance
                event_index += 1
            self.g_ampa *= np.exp(-dt_ms / 2.0)
            self.g_nmda *= np.exp(-dt_ms / 80.0)
            self.g_gaba *= np.exp(-dt_ms / 8.0)
            i_inj = np.zeros(self.n)
            for start, stop, idx, amp in pulses:
                if start <= t < stop:
                    i_inj[idx] += amp * self.area[idx]
            ionic, ica = self._currents(self.v)
            axial_current = -(self.axial_laplacian @ self.v)
            dv = (i_inj - ionic + axial_current) / self.cm
            self._gate_step(dt_ms)
            self.ca += dt_ms * (-0.002 * ica - (self.ca - 0.05) / 80.0)
            self.ca = np.maximum(self.ca, 0.0)
            self.v += dt_ms * dv
            crossed = (previous_v < 0.0) & (self.v >= 0.0)
            if np.any(crossed):
                self.spike_times_ms.extend([float(t + dt_ms)] * int(np.count_nonzero(crossed)))
            previous_v = self.v.copy()
            voltage[k + 1] = self.v
            calcium[k + 1] = self.ca
        return {"time_ms": times, "voltage_mV": voltage, "calcium_uM": calcium}


def audit_q6_topology() -> dict[str, int | bool]:
    """Audit the canonical Q6 graph/cellular counts without mapping it to anatomy."""
    from src.q6_complex import build_q6_complex

    q6 = build_q6_complex()
    b1 = q6.boundary_1.astype(np.int64)
    b2 = q6.boundary_2.astype(np.int64)
    residual = b1 @ b2
    degree = np.sum(np.abs(b1), axis=1)
    return {
        "vertices": len(q6.vertices),
        "edges": len(q6.edges),
        "faces": len(q6.faces),
        "degree_min": int(degree.min()),
        "degree_max": int(degree.max()),
        "boundary_squared_zero": bool(np.count_nonzero(residual) == 0),
    }
