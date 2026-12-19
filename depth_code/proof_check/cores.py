from gen import *
def dR(rel,n):
    d=0
    while d<n and all((d,y) in rel for y in range(d+1,n)): d+=1
    return d
def dL(rel,n):
    d=0
    while d<n and all((x,n-1-d) in rel for x in range(0,n-1-d)): d+=1
    return d
def connected(rel,labels):
    s=mat_sp(rel,labels); return not s.startswith('(')
def cores(k,d1=1,d2=2):
    n=k+d1+d2; out=[]
    for M in G(n):
        if dR(M,n)==d1 and dL(M,n)==d2:
            lab=list(range(d1,n-d2))
            if not connected(M,lab):
                R=frozenset((x-d1,y-d1) for (x,y) in M if d1<=x<n-d2 and d1<=y<n-d2)
                out.append(R)
    return out
