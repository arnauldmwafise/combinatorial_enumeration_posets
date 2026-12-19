"""Checks Theorems 2.32 and 4.20 (model (c)) against the generated families, for small orders."""
import sympy as sp
from gen import G
from segs import segs, sub
from grammar import W, Pg, T_
from cores import cores
# Thm 2.32(i): prefixes/suffixes do not depend on how many elements are cut
assert all(segs(m,0,b)==segs(m,0,1) and segs(m,b,0)==segs(m,1,0) for m in range(1,6) for b in (2,3))
# Thm 2.32(ii): cut pairs are products
for p in range(2,8):
    for i in range(p):
        pairs={(sub(A,0,i),sub(A,i+1,p)) for A in G(p)}
        P=segs(i,0,1) if i else {frozenset()}; Q=segs(p-1-i,1,0) if p-1-i else {frozenset()}
        assert pairs=={(u,v) for u in P for v in Q}
# Thm 2.32(iii): grammars for W and P
for m in range(1,8):
    assert frozenset(x[0] for x in W(m))==segs(m,1,1)
    assert frozenset(x[0] for x in Pg(m))==segs(m,0,1)
# Thm 2.32(iv) and 4.20(ii)
x=sp.symbols('x'); P=(1-sp.sqrt(1-4*(x-x**4)))/(2*(x-x**4))
ser=sp.series(P,x,0,9).removeO()
assert [ser.coeff(x,k) for k in range(9)]==[len(segs(k,0,1)) if k else 1 for k in range(9)]
# Thm 4.20(i): cores at two depth pairs are the disconnected members of T
for k in range(2,7):
    disc=frozenset(t[0] for t in T_(k))
    assert set(cores(k,1,2))==disc==set(cores(k,2,3))
print("all checks passed")
