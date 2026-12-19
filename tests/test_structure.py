"""Structure theorems of Sections 3, 5, 6, 7, 8 checked on all members of small order."""
import pytest

from posetmatrices import (C2, I2, closure, compose, flip, is_connected, left_growth, right_growth)
from posetmatrices.generate import contraction, decomposition_pairs, reverse_search
from posetmatrices.matrices import height, interval, restrict
from posetmatrices.structure import (alternating_trees, box, decode_isp, decode_min, fibonacci_member,
                                     compositions, mirror, phi, psi, up_flagged)

N = 8


@pytest.fixture(scope="module")
def fam():
    return {r: left_growth(r, N) for r in ("general", "min", "max", "boundary", "a", "e")}


def test_theorem_5_3_isp_bijection(fam):
    for n in range(2, N + 1):
        trees = alternating_trees(n)
        images = [phi(T) for T in trees]
        assert len(set(images)) == len(trees)               # Phi injective
        assert set(images) == fam["general"][n]             # G_n = ISP_n
        assert all(decode_isp(M) == T for T, M in zip(trees, images))


def test_theorem_5_6_mirror(fam):
    for n in range(2, N + 1):
        for T in alternating_trees(n):
            assert flip(phi(T)) == phi(mirror(T))


def test_lemma_5_2_hereditary(fam):
    for n in range(3, 7):
        for M in fam["general"][n]:
            for v in range(n):
                assert decode_isp(restrict(M, [u for u in range(n) if u != v])) is not None


def test_theorem_6_3_min_normal_forms(fam):
    for n in range(2, N + 1):
        trees = alternating_trees(n)
        images = [psi(T) for T in trees]
        assert len(set(images)) == len(trees)
        assert set(images) == fam["min"][n]
        assert all(decode_min(M) == T for T, M in zip(trees, images))
        assert fam["max"][n] == {flip(M) for M in fam["min"][n]}


@pytest.mark.parametrize("rule", ["general", "min", "max"])
def test_property_H_and_reverse_search(fam, rule):
    for n in range(3, 8):
        for M in fam[rule][n]:
            for j, beta in decomposition_pairs(M, rule):
                assert contraction(M, j, rule) in fam[rule][n - 1]
    counts = reverse_search(rule, N)
    assert counts == {n: len(fam[rule][n]) for n in range(2, N + 1)}


def test_property_H_fails_for_boundary(fam):
    M = ((1, 2, 7, 11))                       # I2 (+) I2 = K_{2,2}
    from posetmatrices.matrices import chain
    assert compose(chain(3), C2, 2, "boundary") == M
    assert M in fam["boundary"][4] and chain(3) not in fam["boundary"][3]


def test_proposition_3_2_closure_equals_left_growth():
    for rule in ("general", "min", "max", "a", "e"):
        L, Cl = left_growth(rule, 7), closure(rule, 7)
        assert all(L[n] == Cl[n] for n in range(2, 8))
    for rule in ("boundary", "b", "c"):
        L, Cl = left_growth(rule, 6), closure(rule, 6)
        assert any(L[n] != Cl[n] for n in range(2, 7))


def test_theorem_3_4_caterpillars():
    from posetmatrices.formulas import right_growth_general
    H = right_growth("general", 10)
    assert {n: len(H[n]) for n in H} == right_growth_general(10)


def test_lemma_7_1_and_7_2_boundary(fam):
    for n in range(2, N + 1):
        for M in fam["boundary"][n]:
            assert height(M) <= 2


def test_theorem_7_8_box_decomposition():
    A = up_flagged(7)
    gc = left_growth("boundary", 8, "connected")
    for n in range(2, 9):
        built = {box(D, alpha, (1,), 1) for (D, alpha) in A[n - 1]}
        assert built == gc[n]                              # (L, alpha) -> L [x] point is onto
        assert len(built) == len(A[n - 1])                 # and injective
    for m in range(1, 5):                                  # Proposition 7.10(ii)
        for (D, alpha) in A[m]:
            beta = sum(1 << (m - 1 - j) for j in range(m) if (alpha >> j) & 1)
            M = box(D, alpha, flip(D), beta)
            assert flip(M) == M and M in gc[2 * m]


def test_theorem_8_1_fibonacci(fam):
    for rule in ("a", "e"):
        for n in range(2, N + 1):
            built = {fibonacci_member(c, rule) for c in compositions(n) if set(c) <= {1, 2}}
            assert built == fam[rule][n]
