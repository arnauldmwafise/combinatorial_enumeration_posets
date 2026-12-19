"""Classification predicates used in the paper (Sections 5.2, 9).

The semi-dualizability notions of Section 3 of the paper, stated precisely
in Section 5.2 of the paper:

* ``d_L(M)``: largest d such that each of the last d elements lies above all elements
  with smaller labels (``M = M[1..n-d] (+) C_d``); ``d_R`` dually.
* semi-left dualizable: 0 < d_L < n and the core M[1..n-d_L] is disconnected and not
  F-symmetric; semi-right dually.
* double dualizable: n >= 3, last row = reversed first column, #min = #max,
  M[1..n-1] semi-right and M[2..n] semi-left.
"""
from __future__ import annotations

from typing import Dict, Iterable

from .matrices import (Matrix, flip, interval, is_connected, is_selfdual, maximal_elements,
                       minimal_elements)


def d_left(M: Matrix) -> int:
    n, d = len(M), 0
    while d < n and M[n - d - 1] == (1 << (n - d)) - 1:
        d += 1
    return d


def d_right(M: Matrix) -> int:
    n, d = len(M), 0
    while d < n and all((M[a] >> d) & 1 for a in range(d, n)):
        d += 1
    return d


def is_semi_left(M: Matrix) -> bool:
    n, d = len(M), d_left(M)
    if d == 0 or d == n:
        return False
    S = interval(M, 0, n - d)
    return not is_connected(S) and not is_selfdual(S)


def is_semi_right(M: Matrix) -> bool:
    n, d = len(M), d_right(M)
    if d == 0 or d == n:
        return False
    S = interval(M, d, n)
    return not is_connected(S) and not is_selfdual(S)


def is_double_dualizable(M: Matrix) -> bool:
    n = len(M)
    if n < 3:
        return False
    last = [(M[n - 1] >> b) & 1 for b in range(n)]
    first = [M[a] & 1 for a in range(n)]
    if last != first[::-1] or len(minimal_elements(M)) != len(maximal_elements(M)):
        return False
    return is_semi_right(interval(M, 0, n - 1)) and is_semi_left(interval(M, 1, n))


def is_ordinal_sum(M: Matrix) -> bool:
    """M = A (+) B with A, B nonempty (exact test; Procedure 22 of the paper is procedures.is_ordinal_sum_decomposable)."""
    n = len(M)
    for k in range(1, n):
        mask = (1 << k) - 1
        if all(M[a] & mask == mask for a in range(k, n)):
            return True
    return False


STATISTICS = {
    "total": lambda M: True,
    "connected": is_connected,
    "selfdual": is_selfdual,
    "selfdual_conn": lambda M: is_selfdual(M) and is_connected(M),
    "semi_left": is_semi_left,
    "semi_right": is_semi_right,
    "double": is_double_dualizable,
    "ordinal_sum": is_ordinal_sum,
}


def summarize(mats: Iterable[Matrix], keys=("total", "connected", "selfdual", "selfdual_conn")) -> Dict[str, int]:
    out = {k: 0 for k in keys}
    for M in mats:
        for k in keys:
            if STATISTICS[k](M):
                out[k] += 1
    return out
