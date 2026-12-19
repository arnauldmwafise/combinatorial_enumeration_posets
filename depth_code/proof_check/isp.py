import functools
from segs import *
def shift(X,s): return frozenset((x+s,y+s) for (x,y) in X)
def osum(X,a,Y,b): return X|shift(Y,a)|frozenset((x,y+a) for x in range(a) for y in range(b))
def dsum(X,a,Y,b): return X|shift(Y,a)
@functools.lru_cache(None)
def ISP(m):
    if m==1: return frozenset({frozenset()})
    out=set()
    for a in range(1,m):
        for X in ISP(a):
            for Y in ISP(m-a):
                out.add(osum(X,a,Y,m-a)); out.add(dsum(X,a,Y,m-a))
    return frozenset(out)
