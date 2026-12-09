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
