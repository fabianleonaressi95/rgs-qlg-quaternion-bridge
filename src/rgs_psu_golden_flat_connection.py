"""Independent flat U(1) control induced by the fixed golden Q6 frame.

The stacked 3+3 cut-project frame is constant over Q6. Its natural parallel
transport in the associated trivial complex line is therefore the identity.
This control is compared with the independently reconstructed RGS radial-frame
PSU U(1) connection on all 240 Q6 squares.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from .q6_complex import build_q6_complex
from .rgs_ellis_refinement import SOURCE_ARRAY_SHA256, load_rgs_seed_data
from .rgs_psu_carrier_connection_audit import EXPECTED_EDGE_SHA256, _minimal_rotation, _radial_frame
from .rgs_psu_cut_project import golden_cut_project_frame


def _little_endian_q6_faces():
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
        raise AssertionError("Q6 must contain exactly 240 square faces")
    return tuple(faces)


def _oriented_edge_value(values, source, target):
    key = (min(source, target), max(source, target))
    value = values[key]
    return value if (source, target) == key else np.conjugate(value)


def audit_rgs_psu_golden_flat_connection(seed: int = 20261201) -> dict:
    """Compare the golden flat control and RGS PSU U(1) holonomy on every face."""
    data = load_rgs_seed_data()
    x = np.asarray(data.coordinates, dtype=float)
    edges = np.asarray(data.q6_edges, dtype=np.int64)
    if x.shape != (64, 3) or edges.shape != (192, 3):
        raise AssertionError("unexpected RGS seed dimensions")
    edge_digest = hashlib.sha256(
        np.ascontiguousarray(edges, dtype="<i8").tobytes(order="C")
    ).hexdigest()
    if edge_digest != EXPECTED_EDGE_SHA256:
        raise AssertionError("RGS Q6 edge-order hash mismatch")

    p_parallel, p_internal, frame = golden_cut_project_frame()
    if frame.shape != (6, 6):
        raise AssertionError("golden stacked frame must be 6x6")
    frame_residual = float(np.linalg.norm(frame @ frame.T - np.eye(6)))

    golden_increments = {}
    for g0, h0, axis0 in edges:
        g, h, axis = int(g0), int(h0), int(axis0)
        if h != (g | (1 << axis)) or g >= h:
            raise AssertionError("RGS Q6 edge orientation/axis convention changed")
        golden_increments[(g, h)] = frame[:, 5 - axis].copy()

    faces = _little_endian_q6_faces()
    if len(golden_increments) != 192:
        raise AssertionError("expected 192 distinct Q6 edges")
    q6 = build_q6_complex()
    if len(q6.faces) != len(faces) or len(q6.edges) != len(edges):
        raise AssertionError("canonical and RGS Q6 combinatorics disagree")
    canonical_pairs = {(int(a), int(b)) for a, b in q6.edges}
    rgs_pairs = {(int(a), int(b)) for a, b, _axis in edges}
    if canonical_pairs != rgs_pairs:
        raise AssertionError("canonical and RGS Q6 edge sets disagree")
    boundary_residual = (
        q6.boundary_1.astype(np.int64) @ q6.boundary_2.astype(np.int64)
    )

    golden_closures = []
    for face in faces:
        closure = np.zeros(6)
        for a, b in zip(face, face[1:] + face[:1]):
            key = (min(a, b), max(a, b))
            delta = golden_increments[key]
            closure += delta if (a, b) == key else -delta
        golden_closures.append(closure)

    radii = np.linalg.norm(x, axis=1)
    directions = x / radii[:, None]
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

    psu_h = []
    golden_h = []
    for face in faces:
        hp = 1.0 + 0.0j
        for a, b in zip(face, face[1:] + face[:1]):
            hp *= _oriented_edge_value(psu_links, a, b)
        psu_h.append(hp / abs(hp))
        golden_h.append(1.0 + 0.0j)
    psu_h = np.asarray(psu_h, dtype=np.complex128)
    golden_h = np.asarray(golden_h, dtype=np.complex128)
    psu_angles = np.angle(psu_h)
    golden_angles = np.angle(golden_h)
    golden_closures = np.asarray(golden_closures)

    rng = np.random.default_rng(int(seed))
    gauge = np.exp(1j * rng.uniform(-np.pi, np.pi, size=64))
    gauged_psu = {
        key: gauge[key[1]] * value * np.conjugate(gauge[key[0]])
        for key, value in psu_links.items()
    }
    gauged_golden = {
        key: gauge[key[1]] * np.conjugate(gauge[key[0]])
        for key in golden_increments
    }
    gauge_psu_h, gauge_golden_h = [], []
    for face in faces:
        hp = hg = 1.0 + 0.0j
        for a, b in zip(face, face[1:] + face[:1]):
            hp *= _oriented_edge_value(gauged_psu, a, b)
            hg *= _oriented_edge_value(gauged_golden, a, b)
        gauge_psu_h.append(hp / abs(hp))
        gauge_golden_h.append(hg / abs(hg))
    gauge_psu_h = np.asarray(gauge_psu_h)
    gauge_golden_h = np.asarray(gauge_golden_h)

    def circular_max(a, b):
        return float(np.max(np.abs(np.angle(a * np.conjugate(b)))))

    psu_rms = float(np.sqrt(np.mean(psu_angles**2)))
    psu_nontrivial = int(np.count_nonzero(np.abs(psu_angles) > 1e-10))
    golden_flat = bool(np.max(np.abs(golden_angles)) < 1e-14)
    psu_curved = bool(psu_nontrivial > 0)
    return {
        "audit": "RGS_PSU_GOLDEN_FLAT_U1_CONTROL_V1",
        "status": "FLAT_GOLDEN_CONTROL_CONSTRUCTED; CURVED_GOLDEN_TARGET_OPEN",
        "source_hashes": {
            "rgs_coordinate_array_sha256": SOURCE_ARRAY_SHA256["X_Oh_reconstructed_float64"],
            "rgs_q6_edge_array_sha256": SOURCE_ARRAY_SHA256["Q6_edges_int64"],
            "archived_psu_edge_sha256": EXPECTED_EDGE_SHA256,
            "reconstructed_edge_sha256": edge_digest,
        },
        "chain_complex": {
            "B1B2_exact_zero": bool(np.count_nonzero(boundary_residual) == 0),
            "B1B2_max_abs": int(np.max(np.abs(boundary_residual))),
        },
        "conventions": {
            "Q6_vertex_labels": "RGS integer labels 0..63; axis a flips bit 1<<a",
            "golden_channel_axis": "column 5-a of stacked [P_parallel; P_internal]",
            "PSU_connection": "minimal radial SO(3) rotation in local radial frames; U(1) phase atan2(R_local[1,0],R_local[0,0])",
            "target_connection": "identity U(1) link in the fixed global golden trivialization",
            "phase_convention": "SO(2) vector angle, not the half-angle SU(2) lift",
        },
        "combinatorics": {
            "vertices": 64, "edges": int(len(edges)), "faces": len(faces),
            "first_cycle_rank": int(len(edges) - 64 + 1),
        },
        "golden_frame": {
            "parallel_shape": list(p_parallel.shape),
            "internal_shape": list(p_internal.shape),
            "orthogonality_residual": frame_residual,
            "edge_increment_norm_min": float(min(np.linalg.norm(v) for v in golden_increments.values())),
            "edge_increment_norm_max": float(max(np.linalg.norm(v) for v in golden_increments.values())),
            "max_square_increment_closure": float(np.max(np.linalg.norm(golden_closures, axis=1))),
            "all_240_increment_closures_zero": bool(np.max(np.linalg.norm(golden_closures, axis=1)) < 1e-12),
        },
        "golden_flat_target": {
            "face_count": int(len(golden_h)),
            "max_abs_principal_face_phase": float(np.max(np.abs(golden_angles))),
            "all_face_holonomies_identity": golden_flat,
        },
        "psu_source": {
            "face_count": int(len(psu_h)),
            "local_radial_axis_residual": local_axis_residual,
            "local_rotation_orthogonality_residual": local_orthogonality_residual,
            "principal_phase_min": float(psu_angles.min()),
            "principal_phase_max": float(psu_angles.max()),
            "principal_phase_rms": psu_rms,
            "nontrivial_face_count": psu_nontrivial,
            "curvature_nonzero": psu_curved,
        },
        "comparison": {
            "flat_target_matches_psu_face_holonomies": bool(circular_max(psu_h, golden_h) < 1e-10),
            "max_facewise_circular_phase_mismatch": circular_max(psu_h, golden_h),
            "invertible_U1_intertwiner_to_flat_target_obstructed": psu_curved,
            "obstruction_reason": "U(1) conjugation is trivial: a flat target has identity face holonomy, so every source plaquette must also be identity for an invertible covariant fibre map.",
        },
        "gauge_covariance": {
            "seed": int(seed),
            "psu_face_holonomy_max_gauge_residual": circular_max(psu_h, gauge_psu_h),
            "golden_face_holonomy_max_gauge_residual": circular_max(golden_h, gauge_golden_h),
        },
        "epistemic_status": {
            "golden_fixed_frame_and_flat_control": "CONSTRUCTED; NUMERICALLY_AUDITABLE",
            "flat_target_vs_PSU_curvature_obstruction": "FINITE_CANDIDATE_NO_GO_IF_PSU_CURVATURE_NONZERO",
            "independent_curved_golden_connection": "OPEN",
            "global_RGS_PSU_golden_intertwiner": "OPEN",
            "continuum_or_physical_identification": "NOT_ESTABLISHED",
        },
        "pass": bool(
            len(edges) == 192 and len(faces) == 240
            and frame_residual < 1e-12
            and np.max(np.linalg.norm(golden_closures, axis=1)) < 1e-12
            and golden_flat and psu_curved
            and local_axis_residual < 1e-10
            and local_orthogonality_residual < 1e-10
            and circular_max(psu_h, gauge_psu_h) < 1e-10
            and circular_max(golden_h, gauge_golden_h) < 1e-10
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", default="results/rgs_psu_golden_flat_connection.json",
        help="path for the deterministic JSON audit report",
    )
    parser.add_argument("--seed", type=int, default=20261201)
    args = parser.parse_args()
    report = audit_rgs_psu_golden_flat_connection(seed=args.seed)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + chr(10))
    print(json.dumps({
        "output": str(output),
        "pass": report["pass"],
        "psu_nontrivial_faces": report["psu_source"]["nontrivial_face_count"],
        "psu_phase_rms": report["psu_source"]["principal_phase_rms"],
        "flat_target_matches_psu": report["comparison"]["flat_target_matches_psu_face_holonomies"],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
