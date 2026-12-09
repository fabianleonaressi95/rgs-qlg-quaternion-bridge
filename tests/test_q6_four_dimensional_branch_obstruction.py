from src.q6_four_dimensional_branch_obstruction import (
    audit_q6_four_dimensional_branch_obstruction,
    q6_four_cell_catalogue,
    q6_triple_three_face_incidence,
)


def test_q6_four_skeleton_has_sixty_coordinate_four_cells():
    assert len(q6_four_cell_catalogue()) == 60


def test_all_160_coordinate_three_faces_have_triple_incidence():
    faces = q6_triple_three_face_incidence()
    assert len(faces) == 160
    assert {len(face["incident_cells"]) for face in faces} == {3}


def test_total_four_cell_three_face_incidence_is_480():
    audit = audit_q6_four_dimensional_branch_obstruction()
    assert audit["four_cell_three_face_incidences"] == 480
    assert audit["all_four_cells_have_eight_facets"]


def test_codimension_one_condition_rules_out_pl_manifold_with_boundary():
    audit = audit_q6_four_dimensional_branch_obstruction()
    assert audit["three_faces_with_degree_three"] == 160
    assert audit["three_faces_with_manifold_degree"] == 0
    assert not audit["codimension_one_manifold_condition"]
    assert not audit["subdivision_only_can_resolve"]


def test_obstruction_is_reported_without_claiming_a_resolution():
    audit = audit_q6_four_dimensional_branch_obstruction()
    assert audit["status"] == (
        "EXACT_OBSTRUCTION_SUBDIVISION_ONLY_CANNOT_PRODUCE_PL_4_MANIFOLD"
    )
