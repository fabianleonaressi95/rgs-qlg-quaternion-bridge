import numpy as np

from src.quaternionic_branch_junction import (
    Q_STAR,
    audit_quaternionic_three_branch_junction,
    branch_spin_transitions,
    conjugate_pure_axis,
    local_three_sector_link,
    quaternion_power,
)


def test_qstar_is_a_binary_icosahedral_order_six_lift():
    report = audit_quaternionic_three_branch_junction()
    assert report["distance_to_2I"] < 1e-12
    assert np.allclose(quaternion_power(Q_STAR, 3), [-1, 0, 0, 0], atol=1e-14)
    assert np.allclose(quaternion_power(Q_STAR, 6), [1, 0, 0, 0], atol=1e-14)


def test_qstar_cycles_imaginary_quaternion_axes():
    axes = np.eye(3)
    expected = (axes[1], axes[2], axes[0])
    for axis, target in zip(axes, expected):
        assert np.allclose(conjugate_pure_axis(Q_STAR, axis)[1:], target, atol=1e-14)


def test_three_sector_transverse_link_is_a_circle():
    link = local_three_sector_link()
    assert len(link["vertices"]) == 3
    assert len(link["edges"]) == 3
    assert link["vertex_degrees"] == (2, 2, 2)
    assert all(len(interface) == 2 for interface in link["edge_sector_incidence"])


def test_spinor_sees_central_minus_sign_after_three_cyclic_transitions():
    _transitions, holonomy = branch_spin_transitions((1, 1, 1))
    assert np.allclose(holonomy, -np.eye(2), atol=1e-13)


def test_spin_lift_sign_cocycle_can_close_without_changing_so3_links():
    raw, raw_holonomy = branch_spin_transitions((1, 1, 1))
    lifted, lifted_holonomy = branch_spin_transitions((-1, 1, 1))
    assert np.allclose(raw_holonomy, -np.eye(2), atol=1e-13)
    assert np.allclose(lifted_holonomy, np.eye(2), atol=1e-13)
    for a, b in zip(raw, lifted):
        # q and -q define the same SO(3) rotation.
        assert np.allclose(a.conj().T @ a, np.eye(2), atol=1e-13)
        assert np.allclose(b, -a) or np.allclose(b, a)


def test_sheet_exchange_is_not_the_spin_central_sign():
    report = audit_quaternionic_three_branch_junction()
    assert report["sheet_exchange_square_residual"] < 1e-13
    assert report["spin_transport_sheet_exchange_commutator"] < 1e-13
    assert report["spin_central_sign_is_sheet_exchange"] is False


def test_all_q6_triple_junctions_have_unique_pairwise_interfaces():
    from src.quaternionic_branch_junction import audit_global_q6_spin_lift_cocycle
    report = audit_global_q6_spin_lift_cocycle()
    assert report["four_cells"] == 60
    assert report["triple_3faces"] == 160
    assert report["pairwise_interfaces"] == 480
    assert report["pairwise_interface_unique"]
    assert report["cell_adjacency_degrees"] == [16]
    assert report["adjacency_graph_connected"]


def test_global_z2_spin_lift_signs_close_every_junction():
    from src.quaternionic_branch_junction import audit_global_q6_spin_lift_cocycle
    report = audit_global_q6_spin_lift_cocycle()
    assert report["junction_spin_sign_products"] == [-1]
    assert report["all_spin_lift_products_close"]
    assert report["sign_cocycle_conflicts"] == 0
