"""The eleven partial compositions of poset matrices (Table 3 of the paper).

For ``A`` of order ``n``, ``B`` of order ``m`` and a position ``1 <= i <= n``,
``compose(A, B, i, rule)`` returns the block matrix

    [ A11  0  0  ]
    [ U    B  0  ]
    [ X    V  A22]

where ``A11 = A[<i]``, ``A22 = A[>i]``, and ``U, V, X`` are prescribed by the rule:

=========  ===================  ===================  =======  =================================
rule        U                    V                    X        source (EJC 33(2) #P2.37)
=========  ===================  ===================  =======  =================================
general    R_i(A)               C_i(A)               A21      Theorem 2  (square, operad)
min        R_i(A)               C_i(A)^{min(B)}      A21      Theorem 7  (triangledown, operad)
max        R_i(A)^{max(B)}      C_i(A)               A21      Theorem 12 (vartriangle, operad)
boundary   R_i(A)^{max(B)}      C_i(A)^{min(B)}      A21      Theorem 13 (diamond)
a          J                    J                    J        Theorem 1(a)
b          O                    O                    J        Theorem 1(b)
c          J                    O                    J        Theorem 1(c)
d          O                    J                    J        Theorem 1(d)
e          O                    O                    O        Theorem 1(e)
f          O                    J                    O        Theorem 1(f)   (new in this work)
g          J                    O                    O        Theorem 1(g)   (new in this work)
=========  ===================  ===================  =======  =================================

``R_i(A)`` has every row equal to the i-th sub-row r_i(A); ``C_i(A)`` has every
column equal to the i-th sub-column c_i(A); a superscript keeps only the rows
(columns) indexed by maximal (minimal) elements of B.
"""
from __future__ import annotations

from typing import Dict, Tuple

from .matrices import Matrix, maximal_elements, minimal_elements

RULES: Tuple[str, ...] = ("general", "min", "max", "boundary", "a", "b", "c", "d", "e", "f", "g")
EXTREMAL = ("general", "min", "max", "boundary")
BLOCK_CONSTANT = ("a", "b", "c", "d", "e", "f", "g")
OPERADIC = ("general", "min", "max")
#: Duality theorem of the EJC paper (Theorem 10): (A o_i B)^F = A^F o*_{n+1-i} B^F with o* = DUAL[o].
DUAL: Dict[str, str] = {"general": "general", "min": "max", "max": "min", "boundary": "boundary",
                        "a": "a", "b": "b", "c": "d", "d": "c", "e": "e", "f": "g", "g": "f"}
#: Poset description of the block-constant rules (P = P_A, Q = P_B).
DESCRIPTION: Dict[str, str] = {
    "a": "P<i (+) Q (+) P>i", "b": "(P<i (+) P>i) + Q", "c": "P<i (+) (Q + P>i)",
    "d": "(P<i + Q) (+) P>i", "e": "P<i + Q + P>i", "f": "P<i + (Q (+) P>i)",
    "g": "(P<i (+) Q) + P>i",
}

_U_ROW = {"general": "r", "min": "r", "max": "rmax", "boundary": "rmax",
          "a": "J", "c": "J", "g": "J", "b": "O", "d": "O", "e": "O", "f": "O"}
_V_COL = {"general": "c", "max": "c", "min": "cmin", "boundary": "cmin",
          "a": "J", "d": "J", "f": "J", "b": "O", "c": "O", "e": "O", "g": "O"}
_X_BLK = {"general": "A", "min": "A", "max": "A", "boundary": "A",
          "a": "J", "b": "J", "c": "J", "d": "J", "e": "O", "f": "O", "g": "O"}


def compose(A: Matrix, B: Matrix, i: int, rule: str) -> Matrix:
    """Partial composition ``A o_i B`` for 1-based position ``i``."""
    if rule not in _U_ROW:
        raise ValueError(f"unknown rule {rule!r}; expected one of {RULES}")
    p, m = len(A), len(B)
    if not 1 <= i <= p:
        raise ValueError("position out of range")
    i0 = i - 1
    pre = (1 << i0) - 1
    ri = A[i0] & pre
    mins = set(minimal_elements(B))
    maxs = set(maximal_elements(B))
    rows = list(A[:i0])
    for b in range(m):
        u = _U_ROW[rule]
        if u == "r" or (u == "rmax" and b in maxs):
            U = ri
        elif u == "J":
            U = pre
        else:
            U = 0
        rows.append(U | (B[b] << i0))
    vmode, xmode = _V_COL[rule], _X_BLK[rule]
    for a in range(i0 + 1, p):
        X = A[a] & pre if xmode == "A" else (pre if xmode == "J" else 0)
        ci = (A[a] >> i0) & 1
        V = 0
        for b in range(m):
            if vmode == "J" or (vmode == "c" and ci) or (vmode == "cmin" and ci and b in mins):
                V |= 1 << (i0 + b)
        hi = (A[a] >> (i0 + 1)) << (i0 + m)
        rows.append(X | V | hi)
    return tuple(rows)
