import numpy as np

from src.kathara_q6_two_sheet_throat_cylinder import (
    _build_t224_subdivision,
    _product_cylinder_boundaries,
    audit_two_sheet_throat_cylinder,
)
from src.kathara_cellular_complex import audit_kathara_cellular_complex
from src.q6_complex import build_q6_complex


def test_t224_subdivision_retains_shared_johnson_interface():
    target = _build_t224_subdivision(build_q6_complex())
    assert len(target["interface_vertices"]) == 20
    assert len(target["interface_edges"]) == 90
    assert target["interface_degree_min"] == 9
    assert target["interface_degree_max"] == 9
    assert target["boundary_1"].shape == (64, 282)
    assert target["boundary_2"].shape == (282, 330)
    assert np.count_nonzero(
        target["boundary_1"] @ target["S1"]
        - target["S0"] @ build_q6_complex().boundary_1
    ) == 0
    assert np.count_nonzero(
        target["boundary_2"] @ target["S2"]
        - target["S1"] @ build_q6_complex().boundary_2
    ) == 0


def test_product_cylinder_boundaries_square_to_zero():
    k = audit_kathara_cellular_complex()
    q = build_q6_complex()
    t = _build_t224_subdivision(q)
    for b1, b2 in (
        (k.b1, k.b2),
        (t["boundary_1"], t["boundary_2"]),
    ):
        d1, d2, d3 = _product_cylinder_boundaries(b1, b2)
        assert np.count_nonzero(d1 @ d2) == 0
        assert np.count_nonzero(d2 @ d3) == 0


def test_two_sheet_cylinder_dimensions_and_exact_chain_maps():
    a = audit_two_sheet_throat_cylinder()
    assert a.source_dimensions == (24, 54, 41, 10)
    assert a.target_dimensions == (128, 628, 942, 330)
    assert a.source_boundary_squared_zero
    assert a.target_boundary_squared_zero
    assert all(a.chain_map_identities)
    assert all(a.relative_chain_map_identities)


def test_relative_interval_class_maps_isomorphically():
    a = audit_two_sheet_throat_cylinder()
    assert a.source_connected and a.target_connected
    assert a.relative_h1_isomorphism


def test_t224_equatorial_diagonals_and_gate_d_faces_are_retained():
    a = audit_two_sheet_throat_cylinder()
    assert a.interface_vertex_count == 20
    assert a.interface_edge_count == 90
    assert a.interface_degree_min == a.interface_degree_max == 9
    assert a.source_face_count == 10
    assert a.composite_face_rank_mod_prime == 10


def test_throat_model_scope_is_not_overstated():
    a = audit_two_sheet_throat_cylinder()
    assert "not a physical PSU solution" in a.status
