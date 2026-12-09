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
