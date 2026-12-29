"""Procedures 1-22 reproduce the sequences of the paper (n <= 8 for speed)."""
import numpy as np
import pytest

from posetmatrices import procedures as P


def levels(rule, left, nmax):
    _, lev = P.enumerate_operadic_posets(left, [P.I2, P.C2], rule, nmax - 2, workers=2, keep=True)
    return {n: [P.from_signature(s, n) for s in S] for n, S in lev}


@pytest.mark.parametrize("rule,expected", [
    ("general", [6, 22, 90, 394, 1806, 8558]),
    ("minimal", [6, 22, 90, 394, 1806, 8558]),
    ("maximal", [6, 22, 90, 394, 1806, 8558]),
    ("boundary", [5, 15, 52, 201, 841, 3726]),
    ("a", [3, 5, 8, 13, 21, 34]), ("e", [3, 5, 8, 13, 21, 34]),
    ("b", [3, 6, 16, 40, 112, 314]),
    ("c", [4, 10, 28, 80, 244, 774]), ("d", [4, 10, 28, 80, 244, 774]),
    ("f", [4, 10, 28, 80, 244, 774]), ("g", [4, 10, 28, 80, 244, 774]),
])
def test_family_sizes(rule, expected):
    H = P.enumerate_operadic_posets([P.I2, P.C2], [P.I2, P.C2], rule, 6, workers=2)
    assert H == expected


def test_all_generated_matrices_are_valid():
    for rule in P.RULES:
        for n, mats in levels(rule, [P.I2, P.C2], 7).items():
            assert all(P.validate_poset_matrix(M) for M in mats)


def test_classification_general():
    lv = levels("general", [P.C2], 8)
    count = lambda f, n: sum(1 for M in lv[n] if f(M))
    assert [count(P.is_semi_right_dualizable, n) for n in range(3, 9)] == [0, 2, 10, 52, 238, 1130]
    assert [count(P.is_semi_left_dualizable, n) for n in range(3, 9)] == [0, 2, 10, 52, 238, 1130]
    assert [count(P.is_double_dualizable_poset, n) for n in range(3, 9)] == [0, 0, 2, 8, 42, 186]
    assert [count(P.is_ordinal_sum_decomposable, n) for n in range(3, 9)] == [3, 10, 37, 151, 659, 3013]
    assert [count(lambda M: not P.is_not_self_dual(M), n) for n in range(3, 9)] == [1, 3, 3, 11, 11, 45]


def test_ordinal_procedure_counts_other_rules():
    for rule, exp in [("minimal", [3, 8, 25, 91, 367]), ("maximal", [3, 8, 23, 81, 329]),
                      ("boundary", [2, 2, 2, 2, 2])]:
        lv = levels(rule, [P.C2], 7)
        assert [sum(map(P.is_ordinal_sum_decomposable, lv[n])) for n in range(3, 8)] == exp


def test_transforms_are_inverse():
    lv = levels("general", [P.I2, P.C2], 8)
    for n in (5, 6, 7, 8):
        for M in lv[n]:
            if P.is_double_dualizable_poset(M):
                L = P.transform_double_to_semi_left(M, 1, 1)
                R = P.transform_double_to_semi_right(M, 1, 1)
                assert P.is_semi_left_dualizable(L) and P.is_semi_right_dualizable(R)
                assert np.array_equal(P.transform_semi_left_to_double(L, 2), M)
                assert np.array_equal(P.transform_semi_right_to_double(R, 2), M)


def test_validate_diagonal():
    assert not P.validate_poset_matrix(np.array([[0]]))
    assert P.validate_poset_matrix(P.C2)
