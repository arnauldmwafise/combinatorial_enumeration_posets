"""Procedures 1-22 of the paper "Computational and combinatorial enumeration of poset matrices",
https://doi.org/10.31219/osf.io/vg7pr_v2 (Procedure 23, isomorphism classes, is in ``iso/``).

NumPy implementation that follows the numbered procedures of the paper step by step. It is a
cleaned-up form of the ``PosetOperad`` / ``PosetProcessor`` code of the first release
(``legacy/``), with the block compositions (f) and (g) added.

Convention: a poset matrix is lower unitriangular, ``M[i, j] = 1`` iff ``j <= i`` in the poset
(row i = elements below i, column j = elements above j). Positions ``i`` are 1-based as in the paper.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from itertools import islice, product
from typing import Callable, Dict, Iterable, List, Sequence

import numpy as np

Matrix = np.ndarray
I2 = np.array([[1, 0], [0, 1]], dtype=np.int64)
C2 = np.array([[1, 0], [1, 1]], dtype=np.int64)


def chain(n: int) -> Matrix:
    return np.tril(np.ones((n, n), dtype=np.int64))


# --------------------------------------------------------------------------- signatures (2.1)
def signature(M: Matrix) -> int:
    """psi(M) = sum M_ij 2^((i-1)n + (j-1)): the entries read row by row (an n^2-bit integer)."""
    flat = M.astype(np.int64).ravel()
    return int("".join(map(str, flat[::-1])), 2) if flat.size else 0


def from_signature(sig: int, n: int) -> Matrix:
    return np.array([(sig >> k) & 1 for k in range(n * n)], dtype=np.int64).reshape(n, n)


# --------------------------------------------------------------------------- Procedures 3, 4
def get_maximal_elements(M: Matrix) -> List[int]:
    """Procedure 3: 1-based maximal elements (column sum 1)."""
    return [j + 1 for j in np.flatnonzero(M.sum(axis=0) == 1)]


def get_minimal_elements(M: Matrix) -> List[int]:
    """Procedure 3: 1-based minimal elements (row sum 1)."""
    return [i + 1 for i in np.flatnonzero(M.sum(axis=1) == 1)]


def submatrix_U(A: Matrix, B: Matrix, i: int, max_B: Sequence[int] = None) -> Matrix:
    """Procedure 4: Max_i(A,B), rows k in Max(B) equal to r_i(A).

    ``max_B`` is Max(B), computed once by the caller (Procedures 6, 7); it is computed here only if omitted."""
    if max_B is None:
        max_B = get_maximal_elements(B)
    U = np.zeros((B.shape[0], i - 1), dtype=np.int64)
    for k in max_B:
        U[k - 1, :] = A[i - 1, : i - 1]
    return U


def submatrix_V(A: Matrix, B: Matrix, i: int, min_B: Sequence[int] = None) -> Matrix:
    """Procedure 4: Min_i(A,B), columns k in Min(B) equal to c_i(A).

    ``min_B`` is Min(B), computed once by the caller (Procedures 5, 7); it is computed here only if omitted."""
    if min_B is None:
        min_B = get_minimal_elements(B)
    V = np.zeros((A.shape[0] - i, B.shape[0]), dtype=np.int64)
    for k in min_B:
        V[:, k - 1] = A[i:, i - 1]
    return V


# --------------------------------------------------------------------------- template (2.6)
def _assemble(A11, U, B, X, V, A22) -> Matrix:
    a, m, b = A11.shape[0], B.shape[0], A22.shape[0]
    return np.block([
        [A11, np.zeros((a, m + b), dtype=np.int64)],
        [U, B, np.zeros((m, b), dtype=np.int64)],
        [X, V, A22],
    ])


def _blocks(A: Matrix, i: int):
    return A[: i - 1, : i - 1], A[i:, : i - 1], A[i:, i:]


def compose(A: Matrix, B: Matrix, i: int, rule: str, max_B: Sequence[int] = None,
            min_B: Sequence[int] = None) -> Matrix:
    """A o_i B for the eleven compositions of Table 3 (1-based position i).

    ``max_B`` / ``min_B`` are Max(B) / Min(B) when precomputed by the caller."""
    p, q = A.shape[0], B.shape[0]
    A11, A21, A22 = _blocks(A, i)
    r = A[i - 1, : i - 1]
    c = A[i:, i - 1]
    if rule in ("general", "minimal", "maximal", "boundary"):
        U = submatrix_U(A, B, i, max_B) if rule in ("maximal", "boundary") else np.outer(np.ones(q, np.int64), r)
        V = submatrix_V(A, B, i, min_B) if rule in ("minimal", "boundary") else np.outer(c, np.ones(q, np.int64))
        return _assemble(A11, U.reshape(q, i - 1), B, A21, V.reshape(p - i, q), A22)
    u, v, x = BLOCK_TYPES[rule]
    U = np.full((q, i - 1), u, dtype=np.int64)
    V = np.full((p - i, q), v, dtype=np.int64)
    X = np.full((p - i, i - 1), x, dtype=np.int64)
    return _assemble(A11, U, B, X, V, A22)


# (u, v, x) of Procedure 10: 1 = J, 0 = O
BLOCK_TYPES: Dict[str, tuple] = {
    "a": (1, 1, 1), "b": (0, 0, 1), "c": (1, 0, 1), "d": (0, 1, 1),
    "e": (0, 0, 0), "f": (0, 1, 0), "g": (1, 0, 0),
}
RULES = ["general", "minimal", "maximal", "boundary"] + list(BLOCK_TYPES)

# Model names used in the paper (Section 2.2, Table 3); theorem numbers refer to the EJC paper
MODEL_NAMES: Dict[str, str] = {
    "general":  "General Composition Model (Thm. 2)",
    "minimal":  "Minimal Variant Model (Thm. 7)",
    "maximal":  "Maximal Variant Model (Thm. 12)",
    "boundary": "Boundary-Restricted Model (Thm. 13)",
    "a": "Total Propagation Model (Thm. 1(a)): P<i (+) Q (+) P>i",
    "b": "Isolated Variant Model (Thm. 1(b)): (P<i (+) P>i) + Q",
    "c": "Predecessor Dominant Model (Thm. 1(c)): P<i (+) (Q + P>i)",
    "d": "Successor Dominant Model (Thm. 1(d)): (P<i + Q) (+) P>i",
    "e": "Fully Isolated Model (Thm. 1(e)): P<i + Q + P>i",
    "f": "Successor Dominant Detached Model (Thm. 1(f)): P<i + (Q (+) P>i)",
    "g": "Predecessor Dominant Detached Model (Thm. 1(g)): (P<i (+) Q) + P>i",
}
# names of the first-release notebook code
LEGACY_NAMES: Dict[str, str] = {"total": "a", "isolated": "b", "pred_dominant": "c", "succ_dominant": "d",
                                "fully_isolated": "e"}


def generate_compositions(A: Matrix, B: Matrix, rule: str) -> List[Matrix]:
    """(A o_i B)_{i=1..p}. Max(B) and Min(B) are computed once (Step 1 of Procedures 5-7), not once per i."""
    max_B = get_maximal_elements(B) if rule in ("maximal", "boundary") else None
    min_B = get_minimal_elements(B) if rule in ("minimal", "boundary") else None
    return [compose(A, B, i, rule, max_B, min_B) for i in range(1, A.shape[0] + 1)]


def generate_operadic_compositions(A, B):            # Procedure 2
    return generate_compositions(A, B, "general")


def generate_minimal_operadic_compositions(A, B):    # Procedure 5
    return generate_compositions(A, B, "minimal")


def generate_maximal_operadic_compositions(A, B):    # Procedure 6
    return generate_compositions(A, B, "maximal")


def generate_boundary_operadic_compositions(A, B):   # Procedure 7
    return generate_compositions(A, B, "boundary")


def generate_total_operadic_compositions(A, B):      # Procedure 8
    return generate_compositions(A, B, "a")


def generate_disjoint_extension_compositions(A, B):  # Procedure 9
    return generate_compositions(A, B, "e")


def generate_block_compositions(A, B, tau):          # Procedure 10
    return generate_compositions(A, B, tau)


# --------------------------------------------------------------------------- Procedure 1
def enumerate_operadic_posets(initial: Sequence[Matrix], insertion: Sequence[Matrix], rule: str,
                              depth: int, workers: int = 4, keep: bool = False,
                              batch_size: int = 4096):
    """Procedure 1. Returns the list H of level sizes (and the signature sets if keep=True).

    The pairs (sigma_l, sigma_r) of S x V are streamed in batches of ``batch_size``; the orders
    p_{k-1} and q are constants of the layer and are not stored in the tasks.
    """
    p, q = initial[0].shape[0], insertion[0].shape[0]       # Step 1: p_0 and the constant q
    S = {signature(A) for A in initial}
    V = [signature(B) for B in insertion]
    H, levels = [], []

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for _ in range(depth):                               # Step 2
            if not S or not V:                               # Step 2(a): T = S x V is empty
                break

            def task(pair, p_prev=p):
                # Step 2(b): p_prev = p_{k-1} and q are constants of the layer, not task data
                sigma_l, sigma_r = pair
                A, B = from_signature(sigma_l, p_prev), from_signature(sigma_r, q)
                return [signature(M) for M in generate_compositions(A, B, rule)]

            new = set()
            pairs = product(S, V)                            # Step 2(a): pairs streamed, never stored
            while True:
                batch = list(islice(pairs, batch_size))
                if not batch:
                    break
                for sigs in ex.map(task, batch):
                    for sigma in sigs:                       # Step 2(c): explicit insertion
                        new.add(sigma)
            S, p = new, p + q - 1                            # Step 2(d)
            H.append(len(S))
            if keep:
                levels.append((p, S))
    return (H, levels) if keep else H


# --------------------------------------------------------------------------- validation; Procedures 11-14
def validate_poset_matrix(M) -> bool:
    """Input validation (not a numbered procedure of the paper), with an explicit diagonal test."""
    M = np.asarray(M)
    if M.ndim != 2 or M.shape[0] != M.shape[1]:
        return False
    if not np.isin(M, (0, 1)).all():
        return False
    if not (np.array_equal(M, np.tril(M)) or np.array_equal(M, np.triu(M))):
        return False
    if not (np.diag(M) == 1).all():
        return False
    P = M.astype(np.int64) @ M.astype(np.int64)
    return bool(np.array_equal(M == 0, P == 0))


def compute_dual_poset_matrix(M: Matrix) -> Matrix:  # Procedure 11
    return M[::-1, ::-1].T.copy()


def is_not_self_dual(M: Matrix) -> bool:            # Procedure 12
    return not np.array_equal(compute_dual_poset_matrix(M), M)


def is_trivial_poset(M: Matrix) -> bool:            # Procedure 13
    return M.shape == (1, 1) and M[0, 0] == 1


def components(M: Matrix) -> List[List[int]]:
    """Components (0-based) of the comparability graph, by breadth-first search."""
    n = M.shape[0]
    adj = (M + M.T) > 0
    seen, comps = [False] * n, []
    for s in range(n):
        if seen[s]:
            continue
        seen[s], comp, frontier = True, [s], [s]
        while frontier:
            nxt = []
            for v in frontier:
                for w in np.flatnonzero(adj[v]):
                    if not seen[w]:
                        seen[w] = True
                        comp.append(int(w))
                        nxt.append(int(w))
            frontier = nxt
        comps.append(sorted(comp))
    return comps


def is_connected_poset(M: Matrix) -> bool:          # Procedure 14
    n = M.shape[0]
    if n == 0:
        return False
    if n == 1:
        return is_trivial_poset(M)
    return len(components(M)) == 1


# --------------------------------------------------------------------------- Procedures 15-18
def terminal_chain_depth(M: Matrix) -> int:
    n, d = M.shape[0], 0
    while d < n and M[n - d - 1, : n - d].all():
        d += 1
    return d


def initial_chain_depth(M: Matrix) -> int:
    n, d = M.shape[0], 0
    while d < n and M[d:, d].all():
        d += 1
    return d


def _core_ok(S: Matrix) -> bool:
    return (not is_connected_poset(S)) and is_not_self_dual(S)


def is_semi_left_dualizable(M: Matrix) -> bool:     # Procedure 15
    n, d = M.shape[0], terminal_chain_depth(M)
    return 0 < d < n and _core_ok(M[: n - d, : n - d])


def is_semi_right_dualizable(M: Matrix) -> bool:    # Procedure 16
    n, d = M.shape[0], initial_chain_depth(M)
    return 0 < d < n and _core_ok(M[d:, d:])


def is_double_dualizable_poset(M: Matrix) -> bool:  # Procedure 17
    n = M.shape[0]
    if n <= 2:
        return False
    if not np.array_equal(M[-1, :], M[:, 0][::-1]):
        return False
    if len(get_maximal_elements(M)) != len(get_minimal_elements(M)):
        return False
    TL, BR = M[: n - 1, : n - 1], M[1:, 1:]
    if is_semi_right_dualizable(TL) and is_semi_left_dualizable(BR):
        return bool(np.array_equal(TL[1:, 1:], BR[:-1, :-1]))
    return False


def is_semi_equidualizable(M: Matrix) -> bool:      # Procedure 18
    return is_semi_left_dualizable(M) or is_semi_right_dualizable(M) or is_double_dualizable_poset(M)


# --------------------------------------------------------------------------- Procedures 19-20
def ordinal_sum(A: Matrix, B: Matrix) -> Matrix:
    p, q = A.shape[0], B.shape[0]
    R = np.zeros((p + q, p + q), dtype=np.int64)
    R[:p, :p], R[p:, p:], R[p:, :p] = A, B, 1
    return R


def direct_sum(A: Matrix, B: Matrix) -> Matrix:
    p, q = A.shape[0], B.shape[0]
    R = np.zeros((p + q, p + q), dtype=np.int64)
    R[:p, :p], R[p:, p:] = A, B
    return R


def transform_double_to_semi_left(M: Matrix, d1: int, d2: int) -> Matrix:   # Procedure 19
    n = M.shape[0]
    return ordinal_sum(M[d1: n - d2, d1: n - d2], chain(d1 + d2))


def transform_double_to_semi_right(M: Matrix, d1: int, d2: int) -> Matrix:  # Procedure 19
    n = M.shape[0]
    return ordinal_sum(chain(d1 + d2), M[d1: n - d2, d1: n - d2])


def transform_semi_left_to_double(M: Matrix, d: int) -> Matrix:             # Procedure 20
    if d % 2:
        raise ValueError("Procedure 20 requires an even depth d = 2c")
    c, n = d // 2, M.shape[0]
    return ordinal_sum(ordinal_sum(chain(c), M[: n - d, : n - d]), chain(c))


def transform_semi_right_to_double(M: Matrix, d: int) -> Matrix:            # Procedure 20
    return compute_dual_poset_matrix(transform_semi_left_to_double(compute_dual_poset_matrix(M), d))


# --------------------------------------------------------------------------- Procedures 21-22
def is_ordinal_sum_decomposable(M: Matrix) -> bool:
    """Procedure 21 (sound, not complete: see Lemma 3.27 of the paper)."""
    n = M.shape[0]
    if n == 1 and M[0, 0] == 1:
        return True
    ell = c = 0
    v = None
    if n > 2:
        while c < n and M[n - 1, c] == 1 and M[n - 2, c] == 1:
            c += 1
    if c > 0:
        v = np.ones(c, dtype=np.int64)
    else:
        while c < n and M[n - 1, c] == 1 and (M[n - 2, 0] != 1 or n == 2):
            c += 1
    if v is not None:
        ell = 2
        for s in range(n - 3, -1, -1):
            if np.array_equal(M[s, :c], v):
                ell += 1
            else:
                break
        if ell == n:
            ell = n - 1
    c_eff = c - 1 if (c > 1 and ell > 1) else c
    return c_eff + ell == n


def get_principal_submatrix(M: Matrix, W: Iterable[int]) -> Matrix:
    idx = sorted(W)
    return M[np.ix_(idx, idx)]


def is_direct_sum_decomposable(M: Matrix) -> bool:  # Procedure 22
    if is_connected_poset(M):
        return False
    return all(is_ordinal_sum_decomposable(get_principal_submatrix(M, W)) for W in components(M))


CLASSIFIERS: Dict[str, Callable[[Matrix], bool]] = {
    "valid": validate_poset_matrix,
    "connected": is_connected_poset,
    "self_dual": lambda M: not is_not_self_dual(M),
    "semi_left": is_semi_left_dualizable,
    "semi_right": is_semi_right_dualizable,
    "double_dual": is_double_dualizable_poset,
    "semi_equidual": is_semi_equidualizable,
    "ordinal_sum_proc22": is_ordinal_sum_decomposable,
    "direct_sum_proc23": is_direct_sum_decomposable,
}
