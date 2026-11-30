import numpy as np
import pytest

from src.lorentzian_biquaternion_lift import (
    ETA,
    audit_lorentzian_quaternionic_lift,
    boost_spin_lift,
    hermitian_to_minkowski,
    lorentz_matrix_from_sl2c,
    minkowski_to_hermitian,
    rotation_spin_lift,
    sl2c_diagnostics,
)
from src.quaternionic_branch_junction import Q_STAR


def test_minkowski_hermitian_matrix_determinant_identity():
    x = np.array([1.7, 0.2, -0.4, 0.9])
    X = minkowski_to_hermitian(x)
    assert np.allclose(hermitian_to_minkowski(X), x, atol=1e-13)
    assert abs(np.linalg.det(X).real - x @ ETA @ x) < 1e-13


def test_quaternionic_rotation_lift_is_lorentz():
    A = rotation_spin_lift(Q_STAR)
    report = sl2c_diagnostics(A)
    Lambda = lorentz_matrix_from_sl2c(A)
    assert report["is_sl2c"]
    assert np.allclose(Lambda.T @ ETA @ Lambda, ETA, atol=1e-12)
    assert np.allclose(Lambda[0], [1, 0, 0, 0], atol=1e-12)


def test_hermitian_boost_lift_preserves_minkowski_metric():
    A = boost_spin_lift((1, -2, 0.5), 0.73)
    Lambda = lorentz_matrix_from_sl2c(A)
    assert sl2c_diagnostics(A)["is_sl2c"]
    assert np.allclose(Lambda.T @ ETA @ Lambda, ETA, atol=1e-12)
    assert np.linalg.det(Lambda) == pytest.approx(1.0, abs=1e-12)
    assert Lambda[0, 0] >= 1.0


def test_combined_rotation_boost_is_spin_plus_1_3():
    report = audit_lorentzian_quaternionic_lift()
    assert report["sl2c_determinant_error"] < 1e-12
    assert report["minkowski_norm_residual"] < 1e-11
    for item in report["lorentz_diagnostics"].values():
        assert item["metric_residual"] < 1e-11
        assert item["determinant_error"] < 1e-11
        assert item["orthochronous"]


def test_spin_central_sign_projects_to_same_lorentz_map():
    report = audit_lorentzian_quaternionic_lift()
    assert report["central_sign_same_lorentz_map"] < 1e-12
