import numpy as np

from src.q6_hodge12_matroid import audit_full_hodge12_matroid
from src.rgs_q6_equivariant_cochains import build_q6_cochain_complex, induced_cochain_actions
from src.rgs_icosahedral_q6_intertwiner import icosahedral_signed_axis_representation


def _class_index(trace):
    targets = (3.0, -1.0, 0.0, (1.0 + np.sqrt(5.0)) / 2.0, (1.0 - np.sqrt(5.0)) / 2.0)
    i = int(np.argmin(np.abs(np.asarray(targets) - trace)))
    assert abs(targets[i] - trace) < 1e-7
    return i


def test_six_parallel_classes_carry_the_standard_a5_permutation_module():
    report = audit_full_hodge12_matroid()
    classes = [set(c) for c in report["parallel_classes"]]
    assert len(classes) == 6
    edge_to_class = {edge: j for j, cls in enumerate(classes) for edge in cls}
    assert len(edge_to_class) == 192

    complex_data = build_q6_cochain_complex()
    group = icosahedral_signed_axis_representation()
    traces = [[] for _ in range(5)]
    for rotation, signed in zip(group["rotations"], group["signed_permutations"]):
        _p0, p1, _p2 = induced_cochain_actions(signed, complex_data)
        p = np.asarray(p1)
        edge_permutation = [int(np.argmax(np.abs(p[:, j]))) for j in range(192)]
        moved_classes = [
            frozenset(edge_permutation[e] for e in cls) for cls in classes
        ]
        target_index = {frozenset(cls): j for j, cls in enumerate(classes)}
        permutation = [target_index[moved] for moved in moved_classes]
        assert sorted(permutation) == list(range(6))
        permutation_trace = sum(permutation[j] == j for j in range(6))
        traces[_class_index(float(np.trace(rotation)))].append(permutation_trace)

    character = np.array([np.mean(values) for values in traces])
    assert np.allclose(character, [6, 2, 0, 1, 1], atol=1e-12, rtol=0)
    assert np.allclose(character - 1, [5, 1, -1, 0, 0], atol=1e-12, rtol=0)
