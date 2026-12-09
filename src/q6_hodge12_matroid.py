"""Exact Q6 Hodge-12 vector matroids: coexact rank five and full rank six.

The full lambda=12 cochain eigenspace splits equivariantly as the exact
one-dimensional trivial A5 module plus the coexact irreducible five-mode
module. Its coordinate matroid is the natural rank-six AHK candidate:
its Chow top degree is five, matching dim_C(D^IV_5).
All dependence and closure calculations use exact SymPy arithmetic.
"""
from __future__ import annotations

from collections import deque
from functools import lru_cache

import numpy as np
import sympy as sp

from src.rgs_q6_integer_a5_d5_measure import _exact_integer_mode_basis
from src.rgs_q6_equivariant_cochains import (
    build_q6_cochain_complex,
    induced_cochain_actions,
)
from src.rgs_icosahedral_q6_intertwiner import icosahedral_signed_axis_representation


def hodge12_representation_matrix():
    """Exact 192-by-5 row representation of the coexact Hodge-12 sector."""
    _complex, basis = _exact_integer_mode_basis(12)
    if basis.shape != (192, 5) or basis.rank() != 5:
        raise ArithmeticError("coexact Hodge-12 representation must have rank five")
    return basis


def full_hodge12_representation_matrix():
    """Exact 192-by-6 representation of the full lambda=12 cochain eigenspace."""
    c = build_q6_cochain_complex()
    d0 = sp.Matrix(np.asarray(c["D0"], dtype=np.int64).tolist())
    d1 = sp.Matrix(np.asarray(c["D1"], dtype=np.int64).tolist())
    # Full one-cochain Hodge Laplacian: exact + coexact sectors.
    laplacian = d0 * d0.T + d1.T * d1
    nullspace = (laplacian - 12 * sp.eye(192)).nullspace()
    if len(nullspace) != 6:
        raise ArithmeticError(
            f"expected full lambda-12 eigenspace dimension six, got {len(nullspace)}"
        )
    columns = []
    for vector in nullspace:
        denominator = sp.ilcm(*[entry.q for entry in vector])
        columns.append(vector * denominator)
    basis = sp.Matrix.hstack(*columns)
    if basis.shape != (192, 6) or basis.rank() != 6:
        raise ArithmeticError("full Hodge-12 integerized basis must have rank six")
    if (laplacian - 12 * sp.eye(192)) * basis != sp.zeros(192, 6):
        raise ArithmeticError("full Hodge-12 basis fails exact eigen-equation")
    return basis


def _closure_from_generators(rows, generators, ncols):
    """Exact closure of generators in a rational vector representation."""
    if not generators:
        return (
            frozenset(i for i, row in enumerate(rows) if all(x == 0 for x in row)),
            0,
        )
    base = sp.Matrix([rows[i] for i in generators])
    rank = int(base.rank())
    annihilator = base.nullspace()
    closure = set()
    for i, row in enumerate(rows):
        if all(
            sum(row[j] * normal[j] for j in range(ncols)) == 0
            for normal in annihilator
        ):
            closure.add(i)
    return frozenset(closure), rank


def _enumerate_flats_for_basis(basis):
    n_ground, ncols = basis.shape
    rows = [tuple(basis[i, j] for j in range(ncols)) for i in range(n_ground)]
    zero_rows = tuple(i for i, row in enumerate(rows) if all(x == 0 for x in row))
    bottom = frozenset(zero_rows)
    queue = deque([bottom])
    seen = {bottom}
    flat_ranks = {bottom: 0}
    flat_generators = {bottom: tuple()}

    while queue:
        flat = queue.popleft()
        current_rank = flat_ranks[flat]
        if current_rank == ncols:
            continue
        for element in range(n_ground):
            if element in flat:
                continue
            generators = flat_generators[flat] + (element,)
            closure, rank = _closure_from_generators(rows, generators, ncols)
            if rank != current_rank + 1:
                raise ArithmeticError("flat extension failed to increase rank by one")
            if closure not in seen:
                seen.add(closure)
                flat_ranks[closure] = rank
                flat_generators[closure] = generators
                queue.append(closure)

    for flat, rank in flat_ranks.items():
        closure, checked_rank = _closure_from_generators(
            rows, flat_generators[flat], ncols
        )
        if closure != flat or checked_rank != rank:
            raise ArithmeticError("enumerated set is not an exact matroid flat")

    return {
        "basis": basis,
        "rows": rows,
        "flats": tuple(sorted(seen, key=lambda f: (flat_ranks[f], tuple(f)))),
        "flat_ranks": flat_ranks,
        "flat_generators": flat_generators,
        "zero_rows": zero_rows,
    }


@lru_cache(maxsize=1)
def enumerate_hodge12_flats():
    """Enumerate all flats of the coexact rank-five Hodge-12 matroid."""
    return _enumerate_flats_for_basis(hodge12_representation_matrix())


@lru_cache(maxsize=1)
def enumerate_full_hodge12_flats():
    """Enumerate all flats of the full rank-six lambda=12 matroid."""
    return _enumerate_flats_for_basis(full_hodge12_representation_matrix())


def _parallel_classes(rows, zero_rows):
    parallel = {}
    for i, row in enumerate(rows):
        if i in zero_rows:
            continue
        first = next(x for x in row if x != 0)
        normalized = tuple(sp.cancel(x / first) for x in row)
        parallel.setdefault(normalized, []).append(i)
    return tuple(tuple(v) for v in parallel.values())


def _audit_flat_invariance(data):
    flats = set(data["flats"])
    complex_data = build_q6_cochain_complex()
    group = icosahedral_signed_axis_representation()
    failures = 0
    subspace_failures = 0
    basis = data["basis"]
    for signed in group["signed_permutations"]:
        _p0, p1, _p2 = induced_cochain_actions(signed, complex_data)
        p = np.asarray(p1, dtype=np.int64)
        moved_basis = sp.Matrix(p.tolist()) * basis
        if basis.row_join(moved_basis).rank() != basis.cols:
            subspace_failures += 1
        permutation = tuple(int(np.flatnonzero(p[:, j])[0]) for j in range(192))
        for flat in flats:
            if frozenset(permutation[i] for i in flat) not in flats:
                failures += 1
                break
    return int(group["group_order"]), failures, subspace_failures


def _audit_data(data, expected_rank, label):
    basis = data["basis"]
    flats = set(data["flats"])
    flat_ranks = data["flat_ranks"]
    group_order, a5_failures, subspace_failures = _audit_flat_invariance(data)
    rank_distribution = {
        str(r): sum(1 for value in flat_ranks.values() if value == r)
        for r in range(expected_rank + 1)
    }
    parallel = _parallel_classes(data["rows"], data["zero_rows"])
    parallel_sizes = sorted((len(cls) for cls in parallel), reverse=True)
    representatives = [data["rows"][cls[0]] for cls in parallel]
    simplification_rank = (
        int(sp.Matrix(representatives).rank()) if representatives else 0
    )
    bottom = frozenset(data["zero_rows"])
    whole = frozenset(range(basis.rows))
    return {
        "audit": label,
        "ground_set_size": int(basis.rows),
        "representation_shape": list(basis.shape),
        "representation_rank": int(basis.rank()),
        "loop_indices": list(data["zero_rows"]),
        "loop_count": len(data["zero_rows"]),
        "parallel_class_count": len(parallel),
        "parallel_class_sizes": parallel_sizes,
        "parallel_classes": [list(x) for x in parallel],
        "simplification_rank": simplification_rank,
        "parallel_extension_of_free_matroid": (
            len(parallel) == expected_rank
            and simplification_rank == expected_rank
        ),
        "flat_count_including_bottom_and_top": len(flats),
        "flat_rank_distribution": rank_distribution,
        "proper_nonempty_flat_count": sum(
            1 for f in flats if f != bottom and f != whole
        ),
        "A5_group_order": group_order,
        "A5_flat_invariance_failures": a5_failures,
        "A5_exact_subspace_invariance_failures": subspace_failures,
        "loopless": len(data["zero_rows"]) == 0,
        "all_checks_passed": (
            basis.rank() == expected_rank
            and basis.cols == expected_rank
            and a5_failures == 0
            and subspace_failures == 0
        ),
    }


def audit_hodge12_matroid():
    """Exact audit of the coexact rank-five Hodge-12 matroid."""
    report = _audit_data(
        enumerate_hodge12_flats(), 5, "Q6_HODGE12_COEXACT_RANK5_MATROID"
    )
    report["AHK_top_degree_if_loopless"] = 4
    return report


def audit_full_hodge12_matroid():
    """Exact audit of the full rank-six lambda-12 matroid and A5 flats."""
    report = _audit_data(
        enumerate_full_hodge12_flats(), 6, "Q6_HODGE12_FULL_RANK6_MATROID"
    )
    report["AHK_top_degree_if_loopless"] = 5
    report["D5_complex_dimension"] = 5
    report["degree_matches_D5_complex_dimension"] = True
    report["interpretation"] = (
        "The full lambda-12 cochain eigenspace is the canonical "
        "1-dimensional exact plus 5-dimensional coexact A5 module; "
        "this is a Q6-derived rank-six representation, not an adjoined coloop."
    )
    return report


def audit_full_hodge12_decomposition():
    """Certify the exact 1 + 5 = 6 Hodge decomposition and trivial exact line."""
    c = build_q6_cochain_complex()
    d0 = sp.Matrix(np.asarray(c["D0"], dtype=np.int64).tolist())
    d1 = sp.Matrix(np.asarray(c["D1"], dtype=np.int64).tolist())
    vertex_laplacian = d0.T * d0
    vertex_modes = (vertex_laplacian - 12 * sp.eye(64)).nullspace()
    if len(vertex_modes) != 1:
        raise ArithmeticError("expected one lambda-12 vertex eigenmode")
    exact_mode = d0 * vertex_modes[0]
    if exact_mode == sp.zeros(192, 1):
        raise ArithmeticError("lambda-12 vertex mode has zero exact image")

    _complex, coexact_basis = _exact_integer_mode_basis(12)
    full_basis = full_hodge12_representation_matrix()
    combined = coexact_basis.row_join(exact_mode)
    if combined.rank() != 6 or full_basis.row_join(combined).rank() != 6:
        raise ArithmeticError("full lambda-12 space is not exact(1) plus coexact(5)")

    group = icosahedral_signed_axis_representation()
    exact_line_failures = 0
    for signed in group["signed_permutations"]:
        _p0, p1, _p2 = induced_cochain_actions(signed, c)
        moved = sp.Matrix(np.asarray(p1, dtype=np.int64).tolist()) * exact_mode
        if moved != exact_mode:
            exact_line_failures += 1

    return {
        "exact_dimension": 1,
        "coexact_dimension": int(coexact_basis.rank()),
        "full_dimension": int(full_basis.rank()),
        "direct_sum_rank": int(combined.rank()),
        "full_span_rank": int(full_basis.row_join(combined).rank()),
        "A5_exact_line_failures": exact_line_failures,
        "all_checks_passed": (
            len(vertex_modes) == 1
            and combined.rank() == 6
            and full_basis.row_join(combined).rank() == 6
            and exact_line_failures == 0
        ),
        "decomposition": "E12(full) = E12(exact, trivial) direct_sum E12(coexact, V5)",
    }
