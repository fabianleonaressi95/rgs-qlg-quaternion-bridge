import numpy as np

from src.kathara_q6_two_sheet_throat_cylinder import (
    _product_cylinder_boundaries,
    audit_two_sheet_throat_cylinder,
)
from src.kathara_cellular_complex import audit_kathara_cellular_complex
from src.q6_complex import build_q6_complex


def test_product_cylinder_boundaries_square_to_zero():
    k = audit_kathara_cellular_complex()
    q = build_q6_complex()
    for b1, b2 in ((k.b1, k.b2), (q.boundary_1, q.boundary_2)):
        d1, d2, d3 = _product_cylinder_boundaries(b1, b2)
        assert np.count_nonzero(d1 @ d2) == 0
        assert np.count_nonzero(d2 @ d3) == 0


def test_two_sheet_cylinder_dimensions_and_exact_chain_maps():
    a = audit_two_sheet_throat_cylinder()
    assert a.source_dimensions == (24, 54, 41, 10)
    assert a.target_dimensions == (128, 448, 672, 240)
    assert a.source_boundary_squared_zero
    assert a.target_boundary_squared_zero
    assert all(a.chain_map_identities)
    assert all(a.relative_chain_map_identities)


def test_relative_throat_fundamental_class_maps_isomorphically():
    a = audit_two_sheet_throat_cylinder()
    assert a.source_connected and a.target_connected
    assert a.relative_h1_isomorphism


def test_gate_d_faces_are_non_degenerate_and_retained():
    a = audit_two_sheet_throat_cylinder()
    assert a.gate_d_face_count == 10
    assert a.gate_d_face_rank_mod_prime == 10
    assert "not a Lorentzian 4-manifold" in a.status


def test_throat_model_scope_is_not_overstated():
    a = audit_two_sheet_throat_cylinder()
    assert "not a physical PSU solution" in a.status
