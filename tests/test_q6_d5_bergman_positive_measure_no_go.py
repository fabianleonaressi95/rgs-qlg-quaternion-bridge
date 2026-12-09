from fractions import Fraction
from itertools import permutations


def _positive_part_spline(x, i, j):
    linear = x[i] - x[j]
    return max(linear, Fraction(0)) ** 4


def test_braid_wall_witness_is_a_continuous_degree_four_spline():
    # On each braid chamber the sign of x_i-x_j is fixed, so the
    # positive-part expression is either (x_i-x_j)^4 or zero.
    for order in permutations(range(6)):
        x = [Fraction(2 * k - 5, 2) for k in range(6)]
        coordinates = [Fraction(0)] * 6
        for rank, index in enumerate(order):
            coordinates[index] = x[rank]
        assert sum(coordinates) == 0

        for i in range(6):
            for j in range(6):
                if i == j:
                    continue
                linear = coordinates[i] - coordinates[j]
                spline = _positive_part_spline(coordinates, i, j)
                assert linear * spline == max(linear, Fraction(0)) ** 5
                assert spline >= 0

    # Across the wall x_i=x_j both polynomial pieces meet at zero.
    for i in range(6):
        for j in range(i + 1, 6):
            x = [Fraction(-2), Fraction(-1), Fraction(1),
                 Fraction(2), Fraction(0), Fraction(0)]
            x[i] = Fraction(0)
            x[j] = Fraction(0)
            # Restore the sum-zero condition without separating i and j.
            free = [k for k in range(6) if k not in (i, j)]
            x[free[0]] = Fraction(-2)
            x[free[1]] = Fraction(-1)
            x[free[2]] = Fraction(1)
            x[free[3]] = Fraction(2)
            assert sum(x) == 0
            assert _positive_part_spline(x, i, j) == 0
            assert _positive_part_spline(x, j, i) == 0


def test_linear_ideal_witness_is_strictly_positive_on_one_open_side():
    x = [Fraction(5, 2), Fraction(-5, 2),
         Fraction(0), Fraction(0), Fraction(0), Fraction(0)]
    linear = x[0] - x[1]
    spline = _positive_part_spline(x, 0, 1)
    assert linear > 0
    assert spline > 0
    assert linear * spline == linear ** 5
