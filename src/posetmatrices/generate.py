"""Generated families and their generation (Section 2.1 of the paper).

* :func:`left_growth`   -- Definition 2.1 / Procedure 1 (breadth first, hashing)
* :func:`right_growth`  -- the opposite direction (Theorem 2.10)
* :func:`closure`       -- the two-sided closure (Theorem 2.3)
* :func:`reverse_search` -- reverse search (no deduplication, O(n^2) memory; not in the paper)
"""
from __future__ import annotations

from typing import Callable, Dict, Iterable, Iterator, Optional, Set, Tuple

from .matrices import C2, I2, PM2, POINT, Matrix
from .rules import OPERADIC, compose

Family = Dict[int, Set[Matrix]]


def _initial(init: str) -> Tuple[Matrix, ...]:
    if init in ("all", "agg", "aggregated"):
        return PM2
    if init in ("conn", "connected"):
        return (C2,)
    raise ValueError("init must be 'all' or 'connected'")


def left_growth(rule: str, nmax: int, init: str = "all") -> Family:
    """G_n(rule; L) for 2 <= n <= nmax with L = PM(2) ('all') or {C_2} ('connected')."""
    level: Set[Matrix] = set(_initial(init))
    fam: Family = {2: level}
    for n in range(2, nmax):
        nxt: Set[Matrix] = set()
        for A in level:
            for beta in PM2:
                for i in range(1, n + 1):
                    nxt.add(compose(A, beta, i, rule))
        level = nxt
        fam[n + 1] = level
    return fam


def right_growth(rule: str, nmax: int) -> Family:
    """H_n: graft the current matrix into a generator, beta o_j A with j in {1, 2}."""
    level: Set[Matrix] = set(PM2)
    fam: Family = {2: level}
    for n in range(2, nmax):
        level = {compose(beta, A, j, rule) for A in level for beta in PM2 for j in (1, 2)}
        fam[n + 1] = level
    return fam


def closure(rule: str, nmax: int) -> Family:
    """Two-sided closure: smallest family containing PM(2) closed under all A o_i B."""
    fam: Family = {1: {POINT}, 2: set(PM2)}
    for n in range(3, nmax + 1):
        S: Set[Matrix] = set()
        for p in range(2, n):
            q = n - p + 1
            for A in fam[p]:
                for B in fam[q]:
                    for i in range(1, p + 1):
                        S.add(compose(A, B, i, rule))
        fam[n] = S
    del fam[1]
    return fam


# ---------------------------------------------------------------- reverse search
def contraction(M: Matrix, j: int, rule: str) -> Matrix:
    """kappa_j(M) of Lemma 4.4 (1-based j): delete element j+1 (general, min) or j (max)."""
    n = len(M)
    drop = j if rule in ("general", "min") else j - 1      # 0-based index removed
    keep = [v for v in range(n) if v != drop]
    pos = {v: t for t, v in enumerate(keep)}
    out = []
    for v in keep:
        row = 0
        r = M[v]
        while r:
            low = r & -r
            k = low.bit_length() - 1
            r ^= low
            if k in pos:
                row |= 1 << pos[k]
        out.append(row)
    return tuple(out)


def decomposition_pairs(M: Matrix, rule: str) -> Iterator[Tuple[int, Matrix]]:
    """All (j, beta) with M = kappa_j(M) o_j beta, in decreasing canonical order."""
    n = len(M)
    for j in range(n - 1, 0, -1):
        for beta in (C2, I2):
            if compose(contraction(M, j, rule), beta, j, rule) == M:
                yield j, beta


def canonical_pair(M: Matrix, rule: str) -> Optional[Tuple[int, Matrix]]:
    return next(decomposition_pairs(M, rule), None)


def reverse_search(rule: str, nmax: int, init: str = "all",
                   visit: Optional[Callable[[Matrix], None]] = None) -> Dict[int, int]:
    """Reverse search (not in the paper).  Calls ``visit`` once on every member of G_n, 2 <= n <= nmax,
    and returns the counts.  Valid for rules with property (H): general, min, max."""
    if rule not in OPERADIC:
        raise ValueError("reverse search requires property (H): rules general, min, max")
    counts: Dict[int, int] = {}

    def rec(A: Matrix) -> None:
        n = len(A)
        counts[n] = counts.get(n, 0) + 1
        if visit is not None:
            visit(A)
        if n == nmax:
            return
        for i in range(n, 0, -1):
            for beta in (C2, I2):
                M = compose(A, beta, i, rule)
                if canonical_pair(M, rule) == (i, beta):
                    rec(M)

    for B in _initial(init):
        rec(B)
    return counts


def family_counts(fam: Family) -> Dict[int, int]:
    return {n: len(S) for n, S in sorted(fam.items())}
