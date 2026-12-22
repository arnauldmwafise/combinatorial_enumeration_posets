"""Section 2: validity, duality (EJC paper, Theorem 10) and operad axioms (EJC paper)."""
import itertools

import pytest

from posetmatrices import C2, DUAL, I2, OPERADIC, POINT, RULES, compose, flip, is_poset_matrix
from posetmatrices.matrices import all_poset_matrices, cover_relations

SMALL = {n: all_poset_matrices(n) for n in range(1, 5)}


@pytest.mark.parametrize("rule", RULES)
def test_every_rule_produces_poset_matrices(rule):
    for p in range(1, 5):
        for q in range(1, 4):
            for A in SMALL[p]:
                for B in SMALL[q]:
                    for i in range(1, p + 1):
                        assert is_poset_matrix(compose(A, B, i, rule))


@pytest.mark.parametrize("rule", RULES)
def test_duality(rule):
    dual = DUAL[rule]
    for p in range(1, 5):
        for q in range(1, 4):
            for A in SMALL[p]:
                for B in SMALL[q]:
                    for i in range(1, p + 1):
                        assert flip(compose(A, B, i, rule)) == compose(flip(A), flip(B), p + 1 - i, dual)


def _assoc_holds(rule, with_unit):
    for p, q, k in itertools.product(range(1, 4), range(1, 4), range(1, 3)):
        for A in SMALL[p]:
            for B in SMALL[q]:
                for C in SMALL[k]:
                    for i in range(1, p + 1):
                        for j in range(1, q + 1):          # nested
                            if compose(compose(A, B, i, rule), C, i + j - 1, rule) != \
                               compose(A, compose(B, C, j, rule), i, rule):
                                return False
                        for j in range(i + 1, p + 1):      # parallel
                            if compose(compose(A, B, i, rule), C, j + q - 1, rule) != \
                               compose(compose(A, C, j, rule), B, i, rule):
                                return False
    if with_unit:
        for A in SMALL[3]:
            if compose(POINT, A, 1, rule) != A or any(compose(A, POINT, i, rule) != A for i in (1, 2, 3)):
                return False
    return True


@pytest.mark.parametrize("rule", RULES)
def test_operad_axioms(rule):
    if rule in OPERADIC:
        assert _assoc_holds(rule, with_unit=True)
    elif rule in ("a", "e"):
        assert _assoc_holds(rule, with_unit=False)
        assert not _assoc_holds(rule, with_unit=True)
    else:
        assert not _assoc_holds(rule, with_unit=False)


def test_counterexamples_in_proof_of_proposition_2_3():
    L = compose(compose(C2, C2, 1, "boundary"), C2, 2, "boundary")
    R = compose(C2, compose(C2, C2, 2, "boundary"), 1, "boundary")
    assert cover_relations(L) == [(1, 3), (1, 4), (2, 3)]
    assert cover_relations(R) == [(1, 3), (1, 4), (2, 3), (2, 4)]
    assert compose(compose(I2, I2, 1, "b"), POINT, 2, "b") != compose(I2, compose(I2, POINT, 2, "b"), 1, "b")
    for r in "cdfg":
        assert compose(compose(I2, POINT, 1, r), POINT, 2, r) != compose(compose(I2, POINT, 2, r), POINT, 1, r)


def test_local_descriptions_remark_2_1():
    A = (1, 3, 5, 15)
    assert is_poset_matrix(A)
    # min-rule with C2 adds a maximal element covering only i
    M = compose(A, C2, 2, "min")
    assert M[2] == M[1] | (1 << 2) and all(not (M[a] >> 2) & 1 for a in range(3, len(M)))
