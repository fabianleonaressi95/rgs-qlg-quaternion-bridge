from src.q6_hodge12_matroid import (
    enumerate_hodge12_flats,
    audit_hodge12_matroid,
)


def test_hodge12_matroid_has_exact_rank_five_representation():
    data = enumerate_hodge12_flats()
    assert data["basis"].shape == (192, 5)
    assert data["basis"].rank() == 5


def test_hodge12_flat_enumeration_is_closed_and_ranked():
    data = enumerate_hodge12_flats()
    assert len(data["flats"]) == len(data["flat_ranks"])
    assert min(data["flat_ranks"].values()) == 0
    assert max(data["flat_ranks"].values()) == 5
    assert frozenset(range(192)) in data["flat_ranks"]


def test_hodge12_matroid_flats_are_a5_invariant():
    report = audit_hodge12_matroid()
    assert report["A5_group_order"] == 60
    assert report["A5_flat_invariance_failures"] == 0
    assert report["representation_rank"] == 5


from src.q6_hodge12_matroid import (
    enumerate_full_hodge12_flats,
    audit_full_hodge12_matroid,
)


def test_full_hodge12_eigenspace_defines_rank_six_matroid():
    data = enumerate_full_hodge12_flats()
    assert data["basis"].shape == (192, 6)
    assert data["basis"].rank() == 6
    assert max(data["flat_ranks"].values()) == 6


def test_full_hodge12_rank_six_flats_are_a5_invariant():
    report = audit_full_hodge12_matroid()
    assert report["A5_group_order"] == 60
    assert report["A5_flat_invariance_failures"] == 0
    assert report["A5_exact_subspace_invariance_failures"] == 0
    assert report["AHK_top_degree_if_loopless"] == 5
    assert report["degree_matches_D5_complex_dimension"] is True
    assert report["parallel_class_count"] == 6
    assert report["parallel_class_sizes"] == [32, 32, 32, 32, 32, 32]
    assert report["simplification_rank"] == 6
    assert report["parallel_extension_of_free_matroid"] is True
    assert report["loopless"] is True
    assert report["flat_count_including_bottom_and_top"] == 64
    assert report["flat_rank_distribution"] == {
        "0": 1, "1": 6, "2": 15, "3": 20, "4": 15, "5": 6, "6": 1
    }
    assert report["proper_nonempty_flat_count"] == 62


from src.q6_hodge12_matroid import audit_full_hodge12_decomposition


def test_full_hodge12_is_exact_trivial_line_plus_coexact_v5():
    report = audit_full_hodge12_decomposition()
    assert report["exact_dimension"] == 1
    assert report["coexact_dimension"] == 5
    assert report["full_dimension"] == 6
    assert report["direct_sum_rank"] == 6
    assert report["full_span_rank"] == 6
    assert report["A5_exact_line_failures"] == 0
    assert report["all_checks_passed"] is True
