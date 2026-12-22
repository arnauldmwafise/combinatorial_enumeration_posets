"""Poset matrices represented by row bitmasks.

A *poset matrix* of order ``n`` is the lower unitriangular (0,1)-matrix ``M`` of a
naturally labelled poset on ``{1, ..., n}``: ``M[j][k] = 1`` iff ``k <= j`` in the poset.
Throughout the package a poset matrix is a tuple ``rows`` of ``n`` Python integers,
with 0-based labels: bit ``k`` of ``rows[j]`` is the entry ``M[j][k]``. Thus
``rows[j]`` is the bitmask of the principal down-set of ``j`` (it always contains bit
``j``). This is the representation of Section 2.1.1 of the paper; Python integers make
it valid for every order.

All functions are pure, i.e. they never modify their arguments.
"""
from __future__ import annotations

from typing import Iterable, Iterator, List, Sequence, Tuple

Matrix = Tuple[int, ...]

POINT: Matrix = (1,)
I2: Matrix = (0b01, 0b10)   # antichain on two elements (the identity matrix)
C2: Matrix = (0b01, 0b11)   # chain 1 < 2
PM2: Tuple[Matrix, Matrix] = (I2, C2)


def bits(x: int) -> Iterator[int]:
    """Iterate over the positions of the set bits of ``x`` (increasing)."""
    while x:
        low = x & -x
        yield low.bit_length() - 1
        x ^= low


def antichain(n: int) -> Matrix:
    """The identity matrix I_n."""
    return tuple(1 << j for j in range(n))


def chain(n: int) -> Matrix:
    """The lower triangular all-ones matrix C_n."""
    return tuple((1 << (j + 1)) - 1 for j in range(n))


def from_dense(rows: Sequence[Sequence[int]]) -> Matrix:
    """Convert a dense 0/1 matrix (list of rows) to the bitmask representation."""
    return tuple(sum(1 << k for k, v in enumerate(r) if v) for r in rows)


def to_dense(M: Matrix) -> List[List[int]]:
    n = len(M)
    return [[(M[j] >> k) & 1 for k in range(n)] for j in range(n)]


def to_string(M: Matrix) -> str:
    """Compact text form '1000/1100/...' (rows separated by '/')."""
    n = len(M)
    return "/".join("".join("1" if (M[j] >> k) & 1 else "0" for k in range(n)) for j in range(n))


def from_string(s: str) -> Matrix:
    return from_dense([[int(c) for c in row] for row in s.strip().split("/")])


def is_poset_matrix(M: Matrix) -> bool:
    """Lower unitriangular and transitive (Lemma 4.1(i))."""
    for j, r in enumerate(M):
        if not (r >> j) & 1 or r >> (j + 1):
            return False
        for k in bits(r & ~(1 << j)):
            if M[k] & ~r:
                return False
    return True


def restrict(M: Matrix, W: Iterable[int]) -> Matrix:
    """Principal submatrix on the 0-based index set ``W`` (relabelled increasingly)."""
    idx = sorted(W)
    pos = {v: t for t, v in enumerate(idx)}
    out = []
    for v in idx:
        row = 0
        for k in bits(M[v]):
            if k in pos:
                row |= 1 << pos[k]
        out.append(row)
    return tuple(out)


def interval(M: Matrix, lo: int, hi: int) -> Matrix:
    """Principal submatrix on the 0-based interval ``lo, ..., hi-1``."""
    return tuple((M[a] >> lo) & ((1 << (a - lo + 1)) - 1) for a in range(lo, hi))


def direct_sum(A: Matrix, B: Matrix) -> Matrix:
    """A + B: disjoint union, labels of A first."""
    p = len(A)
    return tuple(A) + tuple(r << p for r in B)


def ordinal_sum(A: Matrix, B: Matrix) -> Matrix:
    """A (+) B: every element of A below every element of B."""
    p = len(A)
    full = (1 << p) - 1
    return tuple(A) + tuple((r << p) | full for r in B)


def flip(M: Matrix) -> Matrix:
    """Flip transpose M^F = E M^T E (dual poset, labels reversed)."""
    n = len(M)
    out = [0] * n
    for a in range(n):
        for b in bits(M[a]):
            out[n - 1 - b] |= 1 << (n - 1 - a)
    return tuple(out)


def is_selfdual(M: Matrix) -> bool:
    """F-symmetry M = M^F (self-duality, Definition 1.3)."""
    return flip(M) == M


def components(M: Matrix) -> List[List[int]]:
    """Connected components of the comparability graph, as sorted lists of labels."""
    n = len(M)
    adj = [0] * n
    for a in range(n):
        adj[a] |= M[a]
        for b in bits(M[a]):
            adj[b] |= 1 << a
    seen = 0
    comps = []
    for v in range(n):
        if (seen >> v) & 1:
            continue
        comp = 1 << v
        frontier = comp
        while frontier:
            new = 0
            for u in bits(frontier):
                new |= adj[u]
            frontier = new & ~comp
            comp |= new
        seen |= comp
        comps.append(list(bits(comp)))
    return comps


def is_connected(M: Matrix) -> bool:
    return len(M) > 0 and len(components(M)) == 1


def minimal_elements(M: Matrix) -> List[int]:
    return [j for j, r in enumerate(M) if r == 1 << j]


def maximal_elements(M: Matrix) -> List[int]:
    n = len(M)
    covered = 0
    for a in range(n):
        covered |= M[a] & ~(1 << a)
    return [j for j in range(n) if not (covered >> j) & 1]


def height(M: Matrix) -> int:
    """Number of elements of a longest chain."""
    h = [1] * len(M)
    for a in range(len(M)):
        for b in bits(M[a] & ~(1 << a)):
            h[a] = max(h[a], h[b] + 1)
    return max(h) if h else 0


def cover_relations(M: Matrix) -> List[Tuple[int, int]]:
    """Cover relations (x, y), x < y, with 1-based labels."""
    n = len(M)
    out = []
    for a in range(n):
        strict = M[a] & ~(1 << a)
        for b in bits(strict):
            if not any((M[c] >> b) & 1 for c in bits(strict) if c != b):
                out.append((b + 1, a + 1))
    return sorted(out)


def key(M: Matrix) -> int:
    """Injective integer key: concatenation of the strictly lower parts of the rows."""
    k, sh = 0, 0
    for a in range(1, len(M)):
        k |= (M[a] & ((1 << a) - 1)) << sh
        sh += a
    return k


def from_key(k: int, n: int) -> Matrix:
    out, sh = [1], 0
    for a in range(1, n):
        out.append(((k >> sh) & ((1 << a) - 1)) | (1 << a))
        sh += a
    return tuple(out[:n])


def all_poset_matrices(n: int) -> List[Matrix]:
    """All naturally labelled posets on n elements (OEIS A006455); for small n only."""
    res: List[Matrix] = [()]
    for a in range(n):
        new = []
        for P in res:
            for mask in range(1 << a):
                if all((P[b] & ~(1 << b)) & ~mask == 0 for b in bits(mask)):
                    new.append(P + (mask | (1 << a),))
        res = new
    return res
