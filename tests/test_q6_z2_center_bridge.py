import numpy as np
import pytest

from src.q6_complex import build_q6_complex
from src.rgs_q6_spin_glass import Q6SpinGlass
from src.q6_z2_center_bridge import (
    center_link_signs,
    center_su2_plaquette_traces,
    center_wilson_action,
    gauge_transform_center_links,
    plaquette_center_flux,
)


def test_center_flux_matches_edwards_anderson_frustration():
    model = Q6SpinGlass.random(seed=7301, distribution="bimodal")
    q6 = build_q6_complex()
    np.testing.assert_array_equal(
        plaquette_center_flux(model.edges, model.faces, model.couplings),
        model.frustration(),
    )


def test_center_wilson_action_is_twice_beta_times_frustrated_faces():
    model = Q6SpinGlass.random(seed=7302, distribution="bimodal")
    flux = plaquette_center_flux(model.edges, model.faces, model.couplings)
    beta = 0.37
    expected = 2.0 * beta * int(np.count_nonzero(flux < 0))
    assert center_wilson_action(model.edges, model.faces, model.couplings, beta) == pytest.approx(expected)


def test_normalized_su2_center_trace_equals_z2_flux():
    model = Q6SpinGlass.random(seed=7303, distribution="bimodal")
    flux = plaquette_center_flux(model.edges, model.faces, model.couplings)
    np.testing.assert_array_equal(
        center_su2_plaquette_traces(model.edges, model.faces, model.couplings),
        flux.astype(float),
    )


def test_local_z2_gauge_transform_preserves_every_plaquette_flux():
    model = Q6SpinGlass.random(seed=7304, distribution="gaussian")
    rng = np.random.default_rng(7305)
    eps = rng.choice(np.array([-1, 1], dtype=np.int8), size=model.n_vertices)
    transformed = gauge_transform_center_links(model.edges, model.couplings, eps)
    before = plaquette_center_flux(model.edges, model.faces, model.couplings)
    after = plaquette_center_flux(model.edges, model.faces, transformed)
    np.testing.assert_array_equal(after, before)


def test_zero_bonds_are_rejected_for_center_projection():
    q6 = build_q6_complex()
    couplings = np.ones(len(q6.edges))
    couplings[0] = 0.0
    with pytest.raises(ValueError, match="nonzero"):
        center_link_signs(q6.edges, couplings)
