import numpy as np
import pytest

from src.rgs_edge_spin_connection import sample_edge_levi_civita_connections


def test_flat_two_sheet_coframe_samples_zero_connection_on_all_edges():
    positions = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    edges = np.array([[0, 1], [1, 2], [2, 0]], dtype=int)

    def flat_jet(sheet, point4):
        return np.eye(4), np.zeros((4, 4, 4))

    result = sample_edge_levi_civita_connections(positions, edges, flat_jet)
    assert result["omega_lower"].shape == (2, 3, 4, 4, 4)
    assert np.allclose(result["omega_lower"], 0.0)
    assert np.allclose(result["residuals"], 0.0)
    assert result["connection_kind"] == "torsion-free Levi-Civita"


def test_spatially_varying_coframe_generates_audited_connection_samples():
    positions = np.array([
        [0., 0., 0.],
        [0.8, 0.1, 0.0],
        [0.2, 0.9, 0.3],
    ])
    edges = np.array([[0, 1], [1, 2], [2, 0]], dtype=int)
    rate_by_sheet = (0.17, -0.11)

    def conformal_spatial_jet(sheet, point4):
        rate = rate_by_sheet[sheet]
        x = point4[1]
        scale = np.exp(rate * x)
        coframe = np.diag([1.0, scale, scale, scale])
        derivatives = np.zeros((4, 4, 4), dtype=float)
        for a in (1, 2, 3):
            derivatives[a, a, 1] = rate * scale
        return coframe, derivatives

    result = sample_edge_levi_civita_connections(
        positions, edges, conformal_spatial_jet
    )
    assert result["omega_lower"].shape == (2, 3, 4, 4, 4)
    assert np.linalg.norm(result["omega_lower"]) > 0.0
    assert np.max(result["residuals"]) < 1e-10
    assert np.allclose(
        result["midpoints"][:, 0], 0.0
    )


@pytest.mark.parametrize(
    "positions,edges",
    [
        (np.zeros((3, 2)), np.array([[0, 1]])),
        (np.zeros((3, 3)), np.array([[0, 3]])),
        (np.zeros((3, 3)), np.array([[1, 1]])),
        (np.zeros((3, 3)), np.array([[0.0, 1.0]])),
    ],
)
def test_invalid_graph_input_is_rejected(positions, edges):
    with pytest.raises(ValueError):
        sample_edge_levi_civita_connections(
            positions, edges, lambda sheet, point: (np.eye(4), np.zeros((4, 4, 4)))
        )
