import numpy as np

from src.barycentric_cell_action import (
    audit_barycentric_coframe_variation,
    barycentric_coframe_action,
    central_difference_coframe_gradient,
    complex_step_coframe_gradient,
    exact_cubic_coframe_action,
    triangle_geometry_2d,
)


def _fixture():
    vertices = np.array([[0.0, 0.0], [1.7, 0.1], [0.2, 1.2]])
    coframes = np.array([
        [[1.02, 0.03, 0.00], [0.01, 0.97, 0.02], [0.00, 0.01, 1.04]],
        [[1.08, 0.01, 0.02], [0.03, 1.01, 0.01], [0.02, 0.00, 0.96]],
        [[0.98, 0.02, 0.01], [0.00, 1.04, 0.03], [0.01, 0.02, 1.01]],
    ])
    return vertices, coframes


def test_triangle_covariance_is_positive_and_tangent():
    vertices, _ = _fixture()
    area, centre, sigma = triangle_geometry_2d(vertices)
    assert area > 0
    assert np.allclose(centre, vertices.mean(axis=0))
    assert np.allclose(sigma, sigma.T)
    assert np.linalg.eigvalsh(sigma).min() >= -1e-14


def test_barycentric_hessian_correction_is_exact_for_constant_coframe():
    vertices, coframes = _fixture()
    coframes[:] = np.eye(3)
    approximate = barycentric_coframe_action(vertices, coframes, 1.3, 0.7)
    exact = exact_cubic_coframe_action(vertices, coframes, 1.3, 0.7)
    assert np.isclose(approximate, exact, rtol=1e-13, atol=1e-13)


def test_quadratic_correction_and_cubic_remainder_are_explicit():
    vertices, coframes = _fixture()
    approximate = barycentric_coframe_action(vertices, coframes, 1.2, 0.37)
    exact = exact_cubic_coframe_action(vertices, coframes, 1.2, 0.37)
    assert np.isfinite(approximate)
    assert np.isfinite(exact)
    # The determinant of an affine 3x3 coframe is cubic: the Hessian rule
    # captures its terms through degree two, while the cubic moment remains.
    assert 1e-12 < abs(exact - approximate) < 1e-6


def test_complex_step_variation_matches_independent_central_difference():
    vertices, coframes = _fixture()
    analytic = complex_step_coframe_gradient(vertices, coframes, 1.2, 0.37)
    numeric = central_difference_coframe_gradient(vertices, coframes, 1.2, 0.37, step=2e-6)
    assert np.allclose(analytic, numeric, rtol=2e-7, atol=2e-8)


def test_complete_cell_action_variation_audit():
    vertices, coframes = _fixture()
    report = audit_barycentric_coframe_variation(vertices, coframes)
    assert report["gradient_complex_step_fd_max_abs"] < 2e-8
    assert np.isfinite(report["cubic_quadrature_remainder"])


def test_affine_scalar_gradient_is_recovered_exactly():
    from src.barycentric_cell_action import triangle_p1_gradient
    vertices, _ = _fixture()
    target = np.array([0.73, -1.21])
    values = vertices @ target + 0.44
    assert np.allclose(triangle_p1_gradient(vertices, values), target, atol=1e-14)


def test_scalar_gradient_variation_matches_central_difference():
    from src.barycentric_cell_action import (
        central_difference_scalar_gradient,
        complex_step_scalar_gradient,
    )
    vertices, coframes = _fixture()
    values = np.array([0.2, 1.4, -0.3])
    analytic = complex_step_scalar_gradient(
        vertices, coframes, values, 1.2, 0.37, gradient_coupling=0.8
    )
    numeric = central_difference_scalar_gradient(
        vertices, coframes, values, 1.2, 0.37,
        gradient_coupling=0.8, step=2e-6
    )
    assert np.allclose(analytic, numeric, rtol=2e-7, atol=2e-8)


def test_complete_audit_checks_coframe_and_scalar_variations():
    vertices, coframes = _fixture()
    values = np.array([0.2, 1.4, -0.3])
    report = audit_barycentric_coframe_variation(
        vertices, coframes, scalar_values=values, gradient_coupling=0.8
    )
    assert report["gradient_complex_step_fd_max_abs"] < 2e-8
    assert report["scalar_gradient_fd_max_abs"] < 2e-8
