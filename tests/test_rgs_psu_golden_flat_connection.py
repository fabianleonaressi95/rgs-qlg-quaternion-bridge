from src.rgs_psu_golden_flat_connection import (
    audit_rgs_psu_golden_flat_connection,
)


def test_golden_flat_control_closes_exactly_on_all_q6_squares():
    report = audit_rgs_psu_golden_flat_connection()
    assert report["combinatorics"] == {
        "vertices": 64, "edges": 192, "faces": 240, "first_cycle_rank": 129
    }
    assert report["chain_complex"]["B1B2_exact_zero"]
    assert report["source_hashes"]["reconstructed_edge_sha256"] == report["source_hashes"]["archived_psu_edge_sha256"]
    assert report["golden_frame"]["orthogonality_residual"] < 1e-12
    assert report["golden_frame"]["all_240_increment_closures_zero"]
    assert report["golden_flat_target"]["all_face_holonomies_identity"]


def test_independent_psu_connection_is_curved_and_flat_target_fails_holonomy_test():
    report = audit_rgs_psu_golden_flat_connection()
    assert report["psu_source"]["local_radial_axis_residual"] < 1e-10
    assert report["psu_source"]["local_rotation_orthogonality_residual"] < 1e-10
    assert report["psu_source"]["nontrivial_face_count"] > 0
    assert report["psu_source"]["principal_phase_rms"] > 1e-3
    assert not report["comparison"]["flat_target_matches_psu_face_holonomies"]
    assert report["comparison"]["invertible_U1_intertwiner_to_flat_target_obstructed"]


def test_flat_control_and_psu_face_holonomies_are_gauge_invariant():
    report = audit_rgs_psu_golden_flat_connection(seed=19)
    gauge = report["gauge_covariance"]
    assert gauge["psu_face_holonomy_max_gauge_residual"] < 1e-10
    assert gauge["golden_face_holonomy_max_gauge_residual"] < 1e-10
    assert report["pass"]
