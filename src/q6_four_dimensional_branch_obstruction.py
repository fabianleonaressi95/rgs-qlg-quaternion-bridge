"""Exact incidence obstruction for a manifold subdivision of the Q6 4-skeleton.

The six-cube has 60 coordinate 4-faces. Every coordinate 3-face belongs
to exactly three of them. This is incompatible with a PL 4-manifold with
boundary, where a codimension-one face has one or two incident top cells.
A subdivision preserving the underlying PL space cannot remove this
local branching.
"""
from __future__ import annotations

from itertools import combinations, product


def q6_four_cell_catalogue():
    """Return the 60 coordinate 4-faces of [0,1]^6 in deterministic order."""
    cells = []
    for axes in combinations(range(6), 4):
        fixed_axes = tuple(k for k in range(6) if k not in axes)
        for bits in product((0, 1), repeat=2):
            cells.append((tuple(axes), tuple(zip(fixed_axes, bits))))
    return tuple(cells)


def q6_triple_three_face_incidence():
    """Return each coordinate 3-face and its incident coordinate 4-cells."""
    cells = q6_four_cell_catalogue()
    index = {cell: i for i, cell in enumerate(cells)}
    incidence = []
    for free_axes in combinations(range(6), 3):
        fixed_axes = tuple(k for k in range(6) if k not in free_axes)
        for bits in product((0, 1), repeat=3):
            fixed = dict(zip(fixed_axes, bits))
            incident = []
            for released_axis in fixed_axes:
                axes4 = tuple(sorted((*free_axes, released_axis)))
                fixed4 = tuple((k, fixed[k]) for k in fixed_axes if k != released_axis)
                incident.append(index[(axes4, fixed4)])
            incidence.append({
                "free_axes": tuple(free_axes),
                "fixed_bits": tuple(zip(fixed_axes, bits)),
                "incident_cells": tuple(incident),
            })
    return tuple(incidence)


def audit_q6_four_dimensional_branch_obstruction():
    """Certify the codimension-one incidence obstruction exactly."""
    cells = q6_four_cell_catalogue()
    faces = q6_triple_three_face_incidence()
    cell_facet_degrees = [0] * len(cells)
    face_degrees = []
    for face in faces:
        degree = len(face["incident_cells"])
        face_degrees.append(degree)
        for cell_id in face["incident_cells"]:
            cell_facet_degrees[cell_id] += 1

    incidence_count = sum(face_degrees)
    manifold_codim1_allowed = {1, 2}  # boundary / interior, respectively
    return {
        "four_cell_count": len(cells),
        "three_face_count": len(faces),
        "four_cell_three_face_incidences": incidence_count,
        "three_face_incidence_degrees": sorted(set(face_degrees)),
        "three_faces_with_degree_three": sum(d == 3 for d in face_degrees),
        "three_faces_with_manifold_degree": sum(
            d in manifold_codim1_allowed for d in face_degrees
        ),
        "four_cell_facet_degrees": sorted(set(cell_facet_degrees)),
        "all_four_cells_have_eight_facets": all(d == 8 for d in cell_facet_degrees),
        "codimension_one_manifold_condition": all(
            d in manifold_codim1_allowed for d in face_degrees
        ),
        "subdivision_only_can_resolve": False,
        "status": "EXACT_OBSTRUCTION_SUBDIVISION_ONLY_CANNOT_PRODUCE_PL_4_MANIFOLD",
    }


__all__ = [
    "audit_q6_four_dimensional_branch_obstruction",
    "q6_four_cell_catalogue",
    "q6_triple_three_face_incidence",
]
