"""Lemma 3.22, Theorem 3.23 and Corollary 3.25: on all poset matrices of order n <= 6,
DD_n = {[1]+K+[1]}, SL_{n,2} = {K (+) C2}, SR_{n,2} = {C2 (+) K} with K disconnected and not self-dual,
the three sets are disjoint, and F_L, F_R are fixed-point-free involutions."""
import itertools

import numpy as np

from posetmatrices import procedures as P


def all_poset_matrices(N):
    levels = {1: [np.ones((1, 1), dtype=np.int64)]}
    for n in range(2, N + 1):
        out = []
        for M in levels[n - 1]:
            m = n - 1
            for bits in itertools.product([0, 1], repeat=m):
                if all(not bits[j] or all(bits[k] or not M[j, k] for k in range(m)) for j in range(m)):
                    R = np.zeros((n, n), dtype=np.int64)
                    R[:m, :m], R[m, :m], R[m, m] = M, bits, 1
                    out.append(R)
        levels[n] = out
    return levels


LEVELS = all_poset_matrices(6)
ONE = np.ones((1, 1), dtype=np.int64)
key = lambda M: M.tobytes()


def test_counts_of_poset_matrices():
    assert [len(LEVELS[n]) for n in range(1, 7)] == [1, 2, 7, 40, 357, 4824]


def test_structure_and_involutions():
    for n in range(3, 7):
        cores = [K for K in LEVELS.get(n - 2, []) if not P.is_connected_poset(K) and P.is_not_self_dual(K)]
        DD = [M for M in LEVELS[n] if P.is_double_dualizable_poset(M)]
        SL2 = [M for M in LEVELS[n] if P.is_semi_left_dualizable(M) and P.terminal_chain_depth(M) == 2]
        SR2 = [M for M in LEVELS[n] if P.is_semi_right_dualizable(M) and P.initial_chain_depth(M) == 2]
        dd, sl, sr = ({key(M) for M in X} for X in (DD, SL2, SR2))
        assert dd == {key(P.ordinal_sum(P.ordinal_sum(ONE, K), ONE)) for K in cores}
        assert sl == {key(P.ordinal_sum(K, P.C2)) for K in cores}
        assert sr == {key(P.ordinal_sum(P.C2, K)) for K in cores}
        assert not (dd & sl) and not (dd & sr) and not (sl & sr)

        def F_L(M):
            return P.transform_double_to_semi_left(M, 1, 1) if key(M) in dd else P.transform_semi_left_to_double(M, 2)

        def F_R(M):
            return P.transform_double_to_semi_right(M, 1, 1) if key(M) in dd else P.transform_semi_right_to_double(M, 2)

        for F, part in ((F_L, SL2), (F_R, SR2)):
            for M in DD + part:
                assert np.array_equal(F(F(M)), M) and not np.array_equal(F(M), M)
    assert len([K for K in LEVELS[4] if not P.is_connected_poset(K) and P.is_not_self_dual(K)]) == 16
