import functools
from segs import *
from isp import shift, osum, dsum
E0=frozenset()
ONE=(E0,1); I2=(E0,2); C2=(frozenset({(0,1)}),2)
def O(a,b): return (osum(a[0],a[1],b[0],b[1]),a[1]+b[1]) if a[1] and b[1] else (a if b[1]==0 else b)
def P_(a,b): return (dsum(a[0],a[1],b[0],b[1]),a[1]+b[1]) if a[1] and b[1] else (a if b[1]==0 else b)
EMPTY=(E0,0)
@functools.lru_cache(None)
def W(m):
    if m<=0: return frozenset()
    out=set()
    if m==1: out.add(ONE)
    for Y in W(m-1): out.add(P_(ONE,Y))
    for Y in W(m-2): out.add(P_(C2,Y))
    for a in range(1,m):
        for X in W(a):
            for T in T_(m-a): out.add(O(X,T))
    return frozenset(out)
@functools.lru_cache(None)
def T_(m):  # top blocks: [1] or B+Y disconnected
    out=set()
    if m==1: out.add(ONE)
    if m==2: out.add(I2)
    for Y in W(m-2):
        out.add(P_(I2,Y)); out.add(P_(C2,Y))
    return frozenset(out)
@functools.lru_cache(None)
def Pg(m):  # Seq(T)
    out=set(T_(m))
    for a in range(1,m):
        for U in Pg(a):
            for T in T_(m-a): out.add(O(U,T))
    return frozenset(out)
