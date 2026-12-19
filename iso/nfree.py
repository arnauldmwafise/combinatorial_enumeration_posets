import sys, itertools, numpy as np
import os as _os; sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'src'))
from posetmatrices import procedures as P
def has_N(M):
    n=len(M); lt=[[j!=i and M[i][j]==1 for j in range(n)] for i in range(n)]  # lt[i][j]: j<i
    less=lambda a,b: lt[b][a]
    comp=lambda a,b: less(a,b) or less(b,a)
    for a,b,c,d in itertools.permutations(range(n),4):
        # N: a<b, c<b, c<d, a,d incomparable, a||c, b||d
        if less(a,b) and less(c,b) and less(c,d) and not comp(a,d) and not comp(a,c) and not comp(b,d):
            return True
    return False
for rule in ['b','c','f','boundary','minimal']:
    for n in range(4,9):
        _, lev = P.enumerate_operadic_posets([P.I2,P.C2],[P.I2,P.C2],rule,n-2,workers=1,keep=True)
        k=sum(has_N(P.from_signature(s,n).tolist()) for s in lev[-1][1])
        print(rule,n,len(lev[-1][1]),'with N:',k,flush=True)
