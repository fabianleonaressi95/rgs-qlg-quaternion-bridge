"""Discrete Berry U(1) connection from the golden 3+3 cut-project split.

The candidate complexifies the two projected R^3 coordinates by the declared
row-wise identification z_g = q_parallel(g) + i q_internal(g), then uses
normalized nearest-neighbour overlaps as a discrete Berry link. This is an
independent target candidate: it never reads PSU phases or fitted maps.

The row-wise identification is a modelling choice, not a consequence of the
abstract 3+3 decomposition. The audit therefore labels this as a candidate.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from .rgs_ellis_refinement import SOURCE_ARRAY_SHA256, load_rgs_seed_data
from .rgs_psu_carrier_connection_audit import EXPECTED_EDGE_SHA256, _minimal_rotation, _radial_frame
from .rgs_psu_cut_project import build_cut_project_data


def _faces_little_endian():
    faces = []
    for a in range(6):
        ma = 1 << a
        for b in range(a + 1, 6):
            mb = 1 << b
            for g in range(64):
                if (g & ma) or (g & mb):
                    continue
                ga, gab, gb = g | ma, g | ma | mb, g | mb
                faces.append((g, ga, gab, gb))
    if len(faces) != 240:
        raise AssertionError("expected 240 Q6 square faces")
    return tuple(faces)


def _oriented_link(links, source, target):
    key = (min(source, target), max(source, target))
    value = links[key]
    return value if (source, target) == key else np.conjugate(value)


def _face_holonomies(links, faces):
    out = []
    for face in faces:
        value = 1.0 + 0.0j
        for a, b in zip(face, face[1:] + face[:1]):
            value *= _oriented_link(links, a, b)
        out.append(value / abs(value))
    return np.asarray(out, dtype=np.complex128)


def _tree_intertwiner(source_links, target_links, edges, atol=1e-10):
    """Solve I_h T_gh = S_gh I_g on a spanning tree, then check all edges."""
    adjacency = [[] for _ in range(64)]
    for g0, h0, _axis in edges:
        g, h = int(g0), int(h0)
        adjacency[g].append((h, source_links[(g, h)], target_links[(g, h)]))
        adjacency[h].append((
            g, np.conjugate(source_links[(g, h)]),
            np.conjugate(target_links[(g, h)]),
        ))
    fibre_maps = np.zeros(64, dtype=np.complex128)
    visited = np.zeros(64, dtype=bool)
    fibre_maps[0] = 1.0 + 0.0j
    visited[0] = True
    stack = [0]
    tree_edges = 0
    while stack:
        g = stack.pop()
        for h, t_gh, s_gh in adjacency[g]:
            if visited[h]:
                continue
            fibre_maps[h] = s_gh * fibre_maps[g] / t_gh
            visited[h] = True
            tree_edges += 1
            stack.append(h)
    if not np.all(visited) or tree_edges != 63:
        raise AssertionError("Q6 spanning tree did not reach all 64 vertices")
    residuals = []
    for g0, h0, _axis in edges:
        g, h = int(g0), int(h0)
        residuals.append(abs(fibre_maps[h] * source_links[(g, h)]
                             - target_links[(g, h)] * fibre_maps[g]))
    residual = float(max(residuals))
    return fibre_maps, residual, bool(residual < atol)


def audit_rgs_psu_golden_berry_intertwiner(seed: int = 20261201) -> dict:
    """Compare PSU links with an independently defined golden Berry U(1) line."""
    rgs = load_rgs_seed_data()
    edges = np.asarray(rgs.q6_edges, dtype=np.int64)
    x = np.asarray(rgs.coordinates, dtype=float)
    cut = build_cut_project_data()
    if edges.shape != (192, 3) or x.shape != (64, 3):
        raise AssertionError("unexpected Q6/RGS seed dimensions")
    edge_digest = hashlib.sha256(
        np.ascontiguousarray(edges, dtype="<i8").tobytes(order="C")
    ).hexdigest()
    if edge_digest != EXPECTED_EDGE_SHA256:
        raise AssertionError("RGS Q6 edge-order hash mismatch")
    faces = _faces_little_endian()

    # Declared complexification: pair physical and internal coordinates by row.
    z = np.asarray(cut.q6_parallel + 1j * cut.q6_internal, dtype=np.complex128)
    norms = np.linalg.norm(z, axis=1)
    if np.any(norms <= 1e-14):
        raise AssertionError("golden complexified vertex state has zero norm")
    z = z / norms[:, None]

    berry_links = {}
    overlap_moduli = []
    for g0, h0, _axis in edges:
        g, h = int(g0), int(h0)
        overlap = np.vdot(z[g], z[h])
        modulus = float(abs(overlap))
        if modulus <= 1e-14:
            raise AssertionError("Berry overlap vanishes on a Q6 edge")
        overlap_moduli.append(modulus)
        berry_links[(g, h)] = complex(overlap / modulus)

    # Reconstruct the PSU radial-frame connection independently of golden links.
    directions = x / np.linalg.norm(x, axis=1)[:, None]
    frames = np.asarray([_radial_frame(point) for point in x])
    psu_links = {}
    local_axis_residual = 0.0
    local_orthogonality_residual = 0.0
    for g0, h0, _axis in edges:
        g, h = int(g0), int(h0)
        rotation = _minimal_rotation(directions[g], directions[h])
        local = frames[h].T @ rotation @ frames[g]
        local_axis_residual = max(
            local_axis_residual,
            float(np.linalg.norm(local @ np.array([0.0, 0.0, 1.0])
                                 - np.array([0.0, 0.0, 1.0]))),
        )
        local_orthogonality_residual = max(
            local_orthogonality_residual,
            float(np.linalg.norm(local.T @ local - np.eye(3))),
        )
        angle = float(np.arctan2(local[1, 0], local[0, 0]))
        psu_links[(g, h)] = complex(np.cos(angle), np.sin(angle))

    berry_h = _face_holonomies(berry_links, faces)
    psu_h = _face_holonomies(psu_links, faces)
    phase_mismatch = np.angle(berry_h * np.conjugate(psu_h))
    max_face_mismatch = float(np.max(np.abs(phase_mismatch)))
    facewise_compatible = bool(max_face_mismatch < 1e-10)

    fibre_maps, edge_residual, intertwiner_exists = _tree_intertwiner(
        psu_links, berry_links, edges
    )

    # Independent source/target vertex gauge transformations.
    rng = np.random.default_rng(int(seed))
    gs = np.exp(1j * rng.uniform(-np.pi, np.pi, size=64))
    gt = np.exp(1j * rng.uniform(-np.pi, np.pi, size=64))
    gauged_psu = {
        key: gs[key[1]] * value * np.conjugate(gs[key[0]])
        for key, value in psu_links.items()
    }
    gauged_berry = {
        key: gt[key[1]] * value * np.conjugate(gt[key[0]])
        for key, value in berry_links.items()
    }
    gauged_psu_h = _face_holonomies(gauged_psu, faces)
    gauged_berry_h = _face_holonomies(gauged_berry, faces)
    _, gauged_edge_residual, gauged_intertwiner_exists = _tree_intertwiner(
        gauged_psu, gauged_berry, edges
    )

    def circular_max(a, b):
        return float(np.max(np.abs(np.angle(a * np.conjugate(b)))))

    # For adjacent centred-cube vertices, Re <z_g,z_h> = 2/3 exactly.
    # This proves the discrete Berry link is defined on every Q6 edge.
    overlap_lower_bound = 2.0 / 3.0
    overlap_min = float(min(overlap_moduli))
    report = {
        "audit": "RGS_PSU_GOLDEN_BERRY_U1_INTERTWINER_V1",
        "status": "INDEPENDENT_GOLDEN_BERRY_CANDIDATE_CONSTRUCTED; COMPATIBILITY_TESTED",
        "source_hashes": {
            "rgs_coordinate_array_sha256": SOURCE_ARRAY_SHA256["X_Oh_reconstructed_float64"],
            "rgs_q6_edge_array_sha256": SOURCE_ARRAY_SHA256["Q6_edges_int64"],
            "reconstructed_edge_sha256": edge_digest,
            "archived_psu_edge_sha256": EXPECTED_EDGE_SHA256,
        },
        "candidate_definition": {
            "vertex_state": "z_g = normalize(q_parallel(g) + i*q_internal(g))",
            "inner_product": "Hermitian, conjugate-linear in first argument",
            "edge_link": "S_gh = <z_g,z_h>/|<z_g,z_h>| for the positive RGS Q6 edge",
            "complexification_choice": "pair row i of physical and internal R^3 coordinates",
            "uniqueness": "candidate only; row-wise identification is an explicit extra structure, not forced by an abstract 3+3 split",
        },
        "combinatorics": {
            "vertices": 64, "edges": int(len(edges)), "faces": len(faces),
            "first_cycle_rank": int(len(edges) - 64 + 1),
        },
        "berry_target": {
            "minimum_edge_overlap_modulus": overlap_min,
            "exact_normalized_overlap_real_lower_bound": overlap_lower_bound,
            "all_edge_overlaps_nonzero": bool(overlap_min > 1e-14),
            "principal_face_phase_min": float(np.angle(berry_h).min()),
            "principal_face_phase_max": float(np.angle(berry_h).max()),
            "principal_face_phase_rms": float(np.sqrt(np.mean(np.angle(berry_h)**2))),
            "nontrivial_face_count": int(np.count_nonzero(np.abs(np.angle(berry_h)) > 1e-10)),
        },
        "psu_source": {
            "local_radial_axis_residual": local_axis_residual,
            "local_rotation_orthogonality_residual": local_orthogonality_residual,
            "principal_face_phase_min": float(np.angle(psu_h).min()),
            "principal_face_phase_max": float(np.angle(psu_h).max()),
            "principal_face_phase_rms": float(np.sqrt(np.mean(np.angle(psu_h)**2))),
            "nontrivial_face_count": int(np.count_nonzero(np.abs(np.angle(psu_h)) > 1e-10)),
        },
        "per_face_holonomies": [
            {
                "face_vertices": list(face),
                "psu_principal_phase": float(np.angle(hp)),
                "berry_principal_phase": float(np.angle(hb)),
                "circular_phase_difference": float(np.angle(hb * np.conjugate(hp))),
            }
            for face, hp, hb in zip(faces, psu_h, berry_h)
        ],
        "holonomy_comparison": {
            "max_facewise_circular_phase_mismatch": max_face_mismatch,
            "all_240_face_holonomies_match": facewise_compatible,
            "invertible_U1_intertwiner_exists": intertwiner_exists,
            "tree_gauge_edge_equation_max_residual": edge_residual,
            "global_solution_implies_facewise_compatibility": bool(
                (not intertwiner_exists) or max_face_mismatch < 1e-8
            ),
        },
        "gauge_covariance": {
            "seed": int(seed),
            "psu_face_holonomy_max_gauge_residual": circular_max(psu_h, gauged_psu_h),
            "berry_face_holonomy_max_gauge_residual": circular_max(berry_h, gauged_berry_h),
            "intertwiner_edge_residual_after_independent_gauges": gauged_edge_residual,
            "intertwiner_existence_stable": bool(intertwiner_exists == gauged_intertwiner_exists),
        },
        "epistemic_status": {
            "discrete_Berry_connection": "WELL_DEFINED_FINITE_CANDIDATE",
            "PSU_vs_Berry_holonomy_compatibility": "NUMERICALLY_TESTED_BY_THIS_AUDIT",
            "global_U1_intertwiner": "EXISTS_IF_AND_ONLY_IF_ALL_CYCLE_HOLONOMIES_MATCH",
            "canonicality_of_complexification": "OPEN; ROW_IDENTIFICATION_IS_A_DECLARED_CHOICE",
            "continuum_or_physical_identification": "NOT_ESTABLISHED",
        },
        "pass": bool(
            len(edges) == 192 and len(faces) == 240
            and overlap_min > 1e-14
            and overlap_min + 1e-12 >= overlap_lower_bound
            and local_axis_residual < 1e-10
            and local_orthogonality_residual < 1e-10
            and circular_max(psu_h, gauged_psu_h) < 1e-10
            and circular_max(berry_h, gauged_berry_h) < 1e-10
            and ((not intertwiner_exists) or max_face_mismatch < 1e-8)
            and abs(edge_residual - gauged_edge_residual) < 1e-9
            and intertwiner_exists == gauged_intertwiner_exists
        ),
    }
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="results/rgs_psu_golden_berry_intertwiner.json")
    parser.add_argument("--seed", type=int, default=20261201)
    args = parser.parse_args()
    report = audit_rgs_psu_golden_berry_intertwiner(seed=args.seed)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + chr(10))
    print(json.dumps({
        "output": str(output),
        "pass": report["pass"],
        "facewise_compatible": report["holonomy_comparison"]["all_240_face_holonomies_match"],
        "intertwiner_exists": report["holonomy_comparison"]["invertible_U1_intertwiner_exists"],
        "max_face_mismatch": report["holonomy_comparison"]["max_facewise_circular_phase_mismatch"],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
