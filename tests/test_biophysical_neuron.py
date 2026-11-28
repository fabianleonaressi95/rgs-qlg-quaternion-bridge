"""Regression tests for the first biophysical neuron benchmark."""
import numpy as np

from src.biophysical_neuron import (
    Compartment, Morphology, MulticompartmentNeuron, SynapticEvent,
    audit_q6_topology, hh_rates, make_reference_morphology, stdp_delta,
)


def test_reference_morphology_is_a_connected_tree_with_myelin_nodes():
    morphology = make_reference_morphology()
    assert len(morphology.compartments) == 13
    assert len(morphology.edges) == 12
    kinds = {c.kind for c in morphology.compartments}
    assert {"dendrite", "soma", "axon_initial", "node", "internode"} <= kinds
    internodes = [c for c in morphology.compartments if c.kind == "internode"]
    nodes = [c for c in morphology.compartments if c.kind == "node"]
    assert all(c.cm < 0.1 for c in internodes)
    assert all(c.g_na > 100 for c in nodes)


def test_hodgkin_huxley_rates_are_finite_at_removable_singularities():
    rates = hh_rates(np.array([-55.0, -40.0, -65.0]))
    assert all(np.all(np.isfinite(rate)) for rate in rates)


def test_stdp_has_correct_pre_post_sign_convention():
    assert stdp_delta(10.0) > 0
    assert stdp_delta(-10.0) < 0
    assert stdp_delta(0.0) == 0.0


def test_q6_topology_is_audited_without_identifying_it_with_morphology():
    audit = audit_q6_topology()
    assert audit == {
        "vertices": 64, "edges": 192, "faces": 240,
        "degree_min": 6, "degree_max": 6, "boundary_squared_zero": True,
    }


def test_single_compartment_hh_model_generates_an_action_potential():
    morphology = Morphology(compartments=(Compartment("soma", "soma"),), edges=())
    neuron = MulticompartmentNeuron(morphology)
    result = neuron.simulate(
        duration_ms=25.0, dt_ms=0.01,
        injected_current=[(2.0, 3.0, 0, 12.0)],
    )
    voltage = result["voltage_mV"][:, 0]
    assert voltage.max() > 0.0
    assert np.all(np.isfinite(voltage))


def test_synaptic_event_changes_membrane_trajectory():
    morphology = Morphology(compartments=(Compartment("soma", "soma"),), edges=())
    control = MulticompartmentNeuron(morphology).simulate(15.0, 0.01)
    driven = MulticompartmentNeuron(morphology).simulate(
        15.0, 0.01,
        synaptic_events=[SynapticEvent(2.0, 0, "AMPA", 0.8)],
    )
    assert driven["voltage_mV"][:, 0].max() > control["voltage_mV"][:, 0].max()
    assert np.all(np.isfinite(driven["calcium_uM"]))
