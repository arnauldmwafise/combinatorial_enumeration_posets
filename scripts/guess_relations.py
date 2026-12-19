"""Exact guessing of algebraic / linear-recurrence relations for integer sequences.
Only used to *suggest* formulas, which are then proved in the paper and re-verified
against independently enumerated terms not used in the fit."""
from fractions import Fraction
import sympy as sp

def nullspace_rational(rows, ncols):
    """Return a basis of the right nullspace of an integer matrix (list of lists)."""
    M = sp.Matrix(rows)
    return M.nullspace()

def series_mul(a, b, N):
    c = [0]*N
    for i, x in enumerate(a[:N]):
        if x:
            for j, y in enumerate(b[:N-i]):
                c[i+j] += x*y
    return c

def guess_algebraic(seq, dx, dy, offset_check=4):
    """seq = [a0,a1,...] as power series f. Find P(x,f)=sum c_{jk} x^j f^k = 0.
    Uses all but `offset_check` terms for fitting and the rest for checking."""
    N = len(seq)
    powers = [[1] + [0]*(N-1)]
    for k in range(1, dy+1):
        powers.append(series_mul(powers[-1], seq, N))
    cols = [(j, k) for k in range(dy+1) for j in range(dx+1)]
    unknowns = len(cols)
    Nfit = N - offset_check
    if Nfit < unknowns + 2:
        return None
    rows = []
    for m in range(Nfit):
        rows.append([powers[k][m-j] if m-j >= 0 else 0 for (j, k) in cols])
    ns = nullspace_rational(rows, unknowns)
    if len(ns) != 1:
        return None if len(ns) == 0 else ('degenerate', len(ns))
    v = ns[0]
    den = sp.ilcm(*[sp.fraction(t)[1] for t in v])
    v = [int(t*den) for t in v]
    # check remaining terms
    for m in range(Nfit, N):
        s = sum(v[c]*(powers[k][m-j] if m-j >= 0 else 0) for c, (j, k) in enumerate(cols))
        if s != 0:
            return ('fails-check', m)
    x, y = sp.symbols('x y')
    P = sum(v[c]*x**j*y**k for c, (j, k) in enumerate(cols))
    return sp.factor(P)

def guess_rational(seq, d, check=4):
    return guess_algebraic(seq, d, 1, check)

def guess_holonomic(seq, order, degree, check=4):
    """Find sum_{r=0}^{order} p_r(n) a(n+r) = 0 with deg p_r <= degree."""
    N = len(seq)
    cols = [(r, e) for r in range(order+1) for e in range(degree+1)]
    rows = []
    nfit = N - order - check
    for n in range(nfit):
        rows.append([n**e * seq[n+r] for (r, e) in cols])
    if len(rows) < len(cols) + 2:
        return None
    ns = nullspace_rational(rows, len(cols))
    if len(ns) != 1:
        return None if not ns else ('degenerate', len(ns))
    v = ns[0]; den = sp.ilcm(*[sp.fraction(t)[1] for t in v]); v = [int(t*den) for t in v]
    for n in range(nfit, N - order):
        if sum(v[c]*n**e*seq[n+r] for c, (r, e) in enumerate(cols)) != 0:
            return ('fails-check', n)
    nn = sp.symbols('n')
    return [sp.factor(sum(v[c]*nn**e for c, (r2, e) in enumerate(cols) if r2 == r)) for r in range(order+1)]

if __name__ == '__main__':
    import sys
    seq = [int(t) for t in sys.argv[1].split(',')]
    for dy in range(1, 5):
        for dx in range(1, 7):
            r = guess_algebraic(seq, dx, dy)
            if r is not None and not isinstance(r, tuple):
                print('algebraic', dx, dy, r); sys.exit()
    print('none found')
