import sys, itertools, numpy as np
import os as _os; sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'src'))
from posetmatrices import procedures as P
def dR(M):
    n=len(M); d=0
    while d<n and M[d:,d].all(): d+=1
    return d
def dL(M):
    n=len(M); d=0
    while d<n and M[n-1-d,:n-d].all(): d+=1
    return d
def canon(M):
    n=len(M); best=None
    for p in itertools.permutations(range(n)):
        Q=M[np.ix_(p,p)]
        # keep only lower-triangular representations (linear extensions) to cut cost
        if np.triu(Q,1).any(): continue
        t=Q.tobytes()
        if best is None or t<best: best=t
    return best
rules=sys.argv[1].split(','); nmax=int(sys.argv[2])
for rule in rules:
    _,lev=P.enumerate_operadic_posets([P.I2,P.C2],[P.I2,P.C2],rule,nmax-2,workers=1,keep=True)
    for n,S in lev:
        if n<4: continue
        lab=0; cl=set()
        for s in S:
            M=P.from_signature(s,n); a=dR(M); b=dL(M)
            if a<1 or b<1 or a+b>n-2: continue
            if P.is_connected_poset(M[a:n-b,a:n-b]): continue
            lab+=1
            if n<=8: cl.add(canon(M))
        print(rule,n,lab,len(cl) if n<=8 else '-',flush=True)
