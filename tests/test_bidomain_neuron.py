"""Tests for the discrete graph bidomain solver."""
import numpy as np

from src.bidomain_neuron import GraphBidomain, graph_laplacian


def test_graph_laplacian_is_symmetric_positive_semidefinite():
    lap = graph_laplacian(3, ((0, 1, 2.0), (1, 2, 1.5)))
    assert np.allclose(lap, lap.T)
    assert np.allclose(lap @ np.ones(3), 0.0)
    assert np.linalg.eigvalsh(lap).min() > -1e-12


def test_bidomain_step_fixes_extracellular_gauge_and_satisfies_system():
    edges_i = ((0, 1, 2.0), (1, 2, 1.0))
    edges_e = ((0, 1, 1.0), (1, 2, 3.0))
    model = GraphBidomain(
        3, edges_i, edges_e, capacitance=np.array([1.0, 0.8, 1.2]),
        beta=1.5, gauge_node=0,
    )
    old = np.array([-65.0, -64.0, -63.0])
    ionic = np.array([0.2, -0.1, 0.05])
    applied = np.array([0.0, 0.4, 0.0])
    result = model.step(old, ionic, applied, dt=0.02)
    assert abs(result.gauge_value) < 1e-12
    assert result.residual_inf < 1e-10
    assert np.allclose(
        result.transmembrane_voltage,
        result.intracellular_potential - result.extracellular_potential,
    )


def test_bidomain_zero_current_preserves_uniform_resting_voltage():
    edges = ((0, 1, 1.0), (1, 2, 1.0))
    model = GraphBidomain(3, edges, edges, capacitance=1.0)
    old = np.full(3, -65.0)
    result = model.step(old, np.zeros(3), np.zeros(3), dt=0.01)
    assert np.allclose(result.transmembrane_voltage, old, atol=1e-10)


def test_bidomain_rejects_nonpositive_dt():
    edges = ((0, 1, 1.0),)
    model = GraphBidomain(2, edges, edges)
    try:
        model.step(np.zeros(2), np.zeros(2), np.zeros(2), dt=0.0)
    except ValueError:
        pass
    else:
        raise AssertionError("Expected ValueError for dt=0")
