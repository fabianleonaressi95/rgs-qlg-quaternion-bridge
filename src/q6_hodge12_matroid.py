"""Exact rank-five vector matroid carried by the Q6 Hodge-12 coordinate restrictions.

All dependence, closure, loop, parallel-class and flat computations use
SymPy exact arithmetic. The ground set is the canonically ordered set of
192 Q6 oriented edge coordinates.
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
    """Return the exact 192-by-5 row representation over Q."""
    _complex, basis = _exact_integer_mode_basis(12)
    if basis.shape != (192, 5) or basis.rank() != 5:
        raise ArithmeticError("Hodge-12 coordinate representation must have rank five")
    return basis


def _rank_of_rows(rows, ncols=5):
    if not rows:
        return 0
    return int(sp.Matrix(rows).rank())


def _closure_from_generators(rows, generators, ncols=5):
    """Exact closure of a set of row vectors in Q^ncols."""
    if not generators:
        return frozenset(i for i, row in enumerate(rows) if all(x == 0 for x in row)), 0
    selected = [rows[i] for i in generators]
    base = sp.Matrix(selected)
    rank = int(base.rank())
    annihilator = base.nullspace()
    closure = set()
    for i, row in enumerate(rows):
        if all(sum(row[j] * normal[j] for j in range(ncols)) == 0
               for normal in annihilator):
            closure.add(i)
    return frozenset(closure), rank


@lru_cache(maxsize=1)
def enumerate_hodge12_flats():
    """Enumerate every flat by closure-generation, not subset brute force."""
    basis = hodge12_representation_matrix()
    rows = [tuple(basis[i, j] for j in range(5)) for i in range(192)]
    zero_rows = tuple(i for i, row in enumerate(rows) if all(x == 0 for x in row))

    empty_closure = frozenset(zero_rows)
    queue = deque([empty_closure])
    seen = {empty_closure}
    flat_ranks = {empty_closure: 0}
    # Store a rank-sized independent generator for each flat. This avoids
    # repeatedly row-reducing all (possibly very large) elements of a flat.
    flat_generators = {empty_closure: tuple()}

    while queue:
        flat = queue.popleft()
        current_rank = flat_ranks[flat]
        if current_rank == 5:
            continue
        for element in range(192):
            if element in flat:
                continue
            generators = flat_generators[flat] + (element,)
            closure, rank = _closure_from_generators(rows, generators)
            if rank != current_rank + 1:
                raise ArithmeticError("flat extension failed to increase rank by one")
            if closure not in seen:
                seen.add(closure)
                flat_ranks[closure] = rank
                flat_generators[closure] = generators
                queue.append(closure)

    # Every enumerated set must be closed and have the recorded rank.
    for flat, rank in flat_ranks.items():
        closure, checked_rank = _closure_from_generators(
            rows, flat_generators[flat]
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


def audit_hodge12_matroid():
    """Exact rank, loops, parallel classes, flats and A5 flat invariance."""
    data = enumerate_hodge12_flats()
    rows = data["rows"]
    basis = data["basis"]
    flats = set(data["flats"])
    flat_ranks = data["flat_ranks"]

    parallel = {}
    for i, row in enumerate(rows):
        if i in data["zero_rows"]:
            continue
        key = tuple(row)
        # Normalize a rational vector projectively using its first nonzero entry.
        first = next(x for x in key if x != 0)
        normalized = tuple(sp.cancel(x / first) for x in key)
        parallel.setdefault(normalized, []).append(i)
    parallel_classes = tuple(tuple(v) for v in parallel.values())

    rank_distribution = {
        str(r): sum(1 for value in flat_ranks.values() if value == r)
        for r in range(6)
    }

    complex_data = build_q6_cochain_complex()
    group = icosahedral_signed_axis_representation()
    a5_failures = 0
    for signed in group["signed_permutations"]:
        _p0, p1, _p2 = induced_cochain_actions(signed, complex_data)
        p = np.asarray(p1, dtype=np.int64)
        # p[target, source] = +/-1; the sign is irrelevant to matroid flats.
        permutation = tuple(int(np.flatnonzero(p[:, j])[0]) for j in range(192))
        for flat in flats:
            image = frozenset(permutation[i] for i in flat)
            if image not in flats:
                a5_failures += 1
                break

    return {
        "audit": "Q6_HODGE12_EXACT_VECTOR_MATROID",
        "ground_set_size": 192,
        "representation_shape": list(basis.shape),
        "representation_rank": int(basis.rank()),
        "loop_indices": list(data["zero_rows"]),
        "loop_count": len(data["zero_rows"]),
        "parallel_class_count": len(parallel_classes),
        "parallel_classes": [list(x) for x in parallel_classes],
        "flat_count_including_empty_and_whole": len(flats),
        "flat_rank_distribution": rank_distribution,
        "proper_nonempty_flat_count": sum(
            1 for f in flats
            if f != frozenset(data["zero_rows"]) and flat_ranks[f] < 5
        ),
        "A5_group_order": int(group["group_order"]),
        "A5_flat_invariance_failures": a5_failures,
        "loopless": len(data["zero_rows"]) == 0,
        "all_checks_passed": (
            basis.shape == (192, 5)
            and basis.rank() == 5
            and a5_failures == 0
        ),
        "epistemic_status": {
            "exact": [
                "rational Hodge-12 representation matrix",
                "rank-five representable matroid",
                "loop indices and parallel classes",
                "complete flat enumeration by exact closure",
                "A5 invariance of the flat lattice",
            ],
            "not_yet_computed": [
                "AHK Chow quotient and Hilbert series",
                "degree functional and Lefschetz determinants",
                "Hodge-Riemann signatures",
                "comparison with the D5 Bergman integral",
            ],
        },
    }
