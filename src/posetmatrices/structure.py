"""Structure theorems as algorithms: trees, decoders and the boundary decomposition.

* alternating Schroeder trees and the evaluations Phi (general rule, Theorem 2.8)
  and Psi (min rule, Theorem 2.14); decoders that invert them (Section 2.2.2);
* the up-flagged class A of Section 2.2.9 and the product D [x] E (Proposition 2.23);
* the Fibonacci families of rules (a) and (e) (Theorem 2.28).

A tree is either the string ``'.'`` (a leaf) or a pair ``(colour, children)`` with
``colour in {'S', 'P'}`` and a tuple of at least two children of the other colour.
"""
from __future__ import annotations

from functools import lru_cache
from typing import FrozenSet, List, Optional, Set, Tuple

from .matrices import (C2, I2, POINT, Matrix, bits, direct_sum, interval, is_connected,
                       minimal_elements, ordinal_sum)
from .rules import compose

Tree = object  # '.' or (colour, tuple_of_children)


# ------------------------------------------------------------------ trees
def compositions(n: int, min_parts: int = 1):
    """Compositions of n (tuples of positive parts) with at least ``min_parts`` parts."""
    def rec(m):
        if m == 0:
            yield ()
            return
        for f in range(1, m + 1):
            for rest in rec(m - f):
                yield (f,) + rest
    for c in rec(n):
        if len(c) >= min_parts:
            yield c


@lru_cache(maxsize=None)
def _rooted(n: int, colour: str) -> Tuple[Tree, ...]:
    """Alternating trees with n leaves whose root has the given colour (or a leaf if n=1)."""
    if n == 1:
        return (".",)
    other = "P" if colour == "S" else "S"
    out = []
    for comp in compositions(n, 2):
        def build(parts):
            if not parts:
                yield ()
                return
            for child in _rooted(parts[0], other):
                for rest in build(parts[1:]):
                    yield (child,) + rest
        for children in build(comp):
            out.append((colour, children))
    return tuple(out)


def alternating_trees(n: int) -> List[Tree]:
    """All alternating Schroeder trees with n leaves (r_{n-1} of them)."""
    if n == 1:
        return ["."]
    return list(_rooted(n, "S")) + list(_rooted(n, "P"))


def mirror(T: Tree) -> Tree:
    if T == ".":
        return T
    c, ch = T
    return (c, tuple(mirror(t) for t in reversed(ch)))


# ---------------------------------------------------------- general rule
def phi(T: Tree) -> Matrix:
    """Phi of Theorem 2.8: P -> direct sum, S -> ordinal sum."""
    if T == ".":
        return POINT
    c, ch = T
    M = phi(ch[0])
    for t in ch[1:]:
        M = direct_sum(M, phi(t)) if c == "P" else ordinal_sum(M, phi(t))
    return M


def _cuts(M: Matrix, kind: str) -> List[int]:
    n = len(M)
    out = []
    for k in range(1, n):
        mask = (1 << k) - 1
        rows = [M[a] & mask for a in range(k, n)]
        if kind == "zero" and all(r == 0 for r in rows):
            out.append(k)
        if kind == "full" and all(r == mask for r in rows):
            out.append(k)
    return out


def decode_isp(M: Matrix) -> Optional[Tree]:
    """Decoder (Section 2.2.2): the alternating tree T with phi(T) = M, or None."""
    n = len(M)
    if n == 1:
        return "."
    for kind, colour in (("zero", "P"), ("full", "S")):
        cuts = _cuts(M, kind)
        if cuts:
            pts = [0] + cuts + [n]
            ch = []
            for a, b in zip(pts, pts[1:]):
                t = decode_isp(interval(M, a, b))
                if t is None:
                    return None
                ch.append(t)
            return (colour, tuple(ch))
    return None


def is_isp(M: Matrix) -> bool:
    return decode_isp(M) is not None


# --------------------------------------------------------------- min rule
def omin(A: Matrix, B: Matrix) -> Matrix:
    """A (+)_min B: every minimal element of A below every element of B."""
    p = len(A)
    mn = sum(1 << a for a in minimal_elements(A))
    return tuple(A) + tuple((r << p) | mn for r in B)


def psi(T: Tree) -> Matrix:
    """Psi of Theorem 2.14: P -> direct sum, S -> right-nested (+)_min."""
    if T == ".":
        return POINT
    c, ch = T
    if c == "P":
        M = psi(ch[0])
        for t in ch[1:]:
            M = direct_sum(M, psi(t))
        return M
    M = psi(ch[-1])
    for t in reversed(ch[:-1]):
        M = omin(psi(t), M)
    return M


def decode_min(M: Matrix) -> Optional[Tree]:
    """Inverse of psi (proof of Theorem 2.14); None if M is not in G(min)."""
    n = len(M)
    if n == 1:
        return "."
    zero = _cuts(M, "zero")
    if zero:
        pts = [0] + zero + [n]
        ch = []
        for a, b in zip(pts, pts[1:]):
            t = decode_min(interval(M, a, b))
            if t is None or (t != "." and t[0] == "P"):
                return None
            ch.append(t)
        return ("P", tuple(ch))
    mins = minimal_elements(M)
    mm = sum(1 << b for b in mins)
    U = [e for e in range(n) if e not in mins and (M[e] & mm) == mm]
    if not U or U != list(range(U[0], n)):
        return None
    k = U[0]
    first, rest = decode_min(interval(M, 0, k)), decode_min(interval(M, k, n))
    if first is None or rest is None or (first != "." and first[0] == "S"):
        return None
    tail = rest[1] if rest != "." and rest[0] == "S" else (rest,)
    T = ("S", (first,) + tuple(tail))
    return T if psi(T) == M else None


# --------------------------------------------------------- boundary rule
AObject = Tuple[Matrix, int]   # (poset matrix, bitmask of the active set alpha)


def up_flagged(kmax: int) -> List[Set[AObject]]:
    """The classes A_k, 1 <= k <= kmax, of Section 2.2.9 (index 0 unused)."""
    out: List[Set[AObject]] = [set(), {(POINT, 1)}]
    for k in range(2, kmax + 1):
        S: Set[AObject] = set()
        for (D, act) in out[k - 1]:
            for i in range(1, k):
                a_i = (act >> (i - 1)) & 1
                low = act & ((1 << (i - 1)) - 1)
                high = (act >> i) << (i + 1)
                S.add((compose(D, I2, i, "boundary"), low | high | (a_i << (i - 1)) | (a_i << i)))
                S.add((compose(D, C2, i, "boundary"), low | high | (a_i << (i - 1))))
        out.append(S)
    return out


def box(D: Matrix, alpha: int, E: Matrix, beta: int) -> Matrix:
    """D [x] E: cross relations alpha x beta (Definition 2.21)."""
    k = len(D)
    return tuple(D) + tuple((r << k) | (alpha if (beta >> j) & 1 else 0) for j, r in enumerate(E))


# -------------------------------------------------------- rules (a), (e)
def fibonacci_member(parts, rule: str) -> Matrix:
    """Theorem 2.28: block sums for a composition into parts 1, 2."""
    if rule == "a":
        blocks, op = {1: POINT, 2: I2}, ordinal_sum
    elif rule == "e":
        blocks, op = {1: POINT, 2: C2}, direct_sum
    else:
        raise ValueError("rule must be 'a' or 'e'")
    M = blocks[parts[0]]
    for c in parts[1:]:
        M = op(M, blocks[c])
    return M
