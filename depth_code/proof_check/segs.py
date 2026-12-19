from gen import *
def sub(M,lo,hi):  # principal submatrix on labels lo..hi-1, relabelled
    return frozenset((x-lo,y-lo) for (x,y) in M if lo<=x<hi and lo<=y<hi)
def segs(m,a,b):  # A[a .. p-1-b] for A in G(m+a+b)
    p=m+a+b
    return frozenset(sub(A,a,p-b) for A in G(p))
