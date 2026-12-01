from src.rgs_psu_golden_berry_intertwiner import (
    audit_rgs_psu_golden_berry_intertwiner,
)


def test_golden_berry_links_are_well_defined_on_every_q6_edge():
    report = audit_rgs_psu_golden_berry_intertwiner()
    assert report["combinatorics"] == {
        "vertices": 64, "edges": 192, "faces": 240, "first_cycle_rank": 129
    }
    berry = report["berry_target"]
    assert berry["all_edge_overlaps_nonzero"]
    assert berry["minimum_edge_overlap_modulus"] >= 2.0 / 3.0 - 1e-12


def test_face_holonomy_and_global_u1_intertwiner_checks_are_consistent():
    report = audit_rgs_psu_golden_berry_intertwiner()
    comparison = report["holonomy_comparison"]
    assert comparison["facewise_and_global_tests_agree"]
    if comparison["all_240_face_holonomies_match"]:
        assert comparison["invertible_U1_intertwiner_exists"]
        assert comparison["tree_gauge_edge_equation_max_residual"] < 1e-10
    else:
        assert not comparison["invertible_U1_intertwiner_exists"]
        assert comparison["tree_gauge_edge_equation_max_residual"] >= 1e-10


def test_berry_and_psu_holonomies_are_independently_gauge_covariant():
    report = audit_rgs_psu_golden_berry_intertwiner(seed=29)
    gauge = report["gauge_covariance"]
    assert gauge["psu_face_holonomy_max_gauge_residual"] < 1e-10
    assert gauge["berry_face_holonomy_max_gauge_residual"] < 1e-10
    assert gauge["intertwiner_existence_stable"]
    assert report["pass"]
