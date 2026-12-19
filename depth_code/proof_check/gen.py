# model (c): M = A[<i] (+) (B + A[>i]); matrices as frozenset of pairs (a,b) meaning a<b (a below b), labels 0..n-1
import itertools, functools
def comp(A,p,i,B):
    # A: set of (x,y) x<y in order, labels 0..p-1 ; B: 'I' or 'C'
    rel=set()
    def nl(x): return x if x<i else x+1   # labels after i shift by 1 (B occupies i,i+1)
    for (x,y) in A:
        if x<i and y<i: rel.add((x,y))
        elif x>i and y>i: rel.add((nl(x),nl(y)))
    n=p+1
    for y in range(i,n):
        for x in range(i): rel.add((x,y))
    if B=='C': rel.add((i,i+1))
    return frozenset(rel)
@functools.lru_cache(None)
def G(n):
    if n==2: return frozenset({frozenset(), frozenset({(0,1)})})
    out=set()
    for A in G(n-1):
        for i in range(n-1):
            for B in 'IC': out.add(comp(A,n-1,i,B))
    return frozenset(out)
def mat_sp(rel,labels):
    # SP decomposition string with labels
    labels=list(labels)
    if len(labels)==1: return str(labels[0])
    # components of comparability graph
    S=set(labels)
    adj={v:set() for v in labels}
    for (x,y) in rel:
        if x in S and y in S: adj[x].add(y); adj[y].add(x)
    comps=[];seen=set()
    for v in labels:
        if v in seen: continue
        st=[v];c=[]
        seen.add(v)
        while st:
            u=st.pop();c.append(u)
            for w in adj[u]:
                if w not in seen: seen.add(w);st.append(w)
        comps.append(sorted(c))
    if len(comps)>1: return '('+' + '.join(mat_sp(rel,c) for c in sorted(comps))+')'
    # series: find minimal elements set that is below everything else -> split by levels of ordinal sum
    # ordinal decomposition: components of incomparability graph
    adj={v:set() for v in labels}
    for x in labels:
        for y in labels:
            if x!=y and (x,y) not in rel and (y,x) not in rel: adj[x].add(y)
    comps=[];seen=set()
    for v in labels:
        if v in seen: continue
        st=[v];c=[];seen.add(v)
        while st:
            u=st.pop();c.append(u)
            for w in adj[u]:
                if w not in seen: seen.add(w);st.append(w)
        comps.append(sorted(c))
    if len(comps)==1: return 'N?'
    # order comps by poset order
    comps.sort(key=lambda c: sum(1 for x in labels for y in c if (x,y) in rel))
    return '['+' < '.join(mat_sp(rel,c) for c in comps)+']'
