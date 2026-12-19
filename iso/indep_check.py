"""Independent count of isomorphism classes: families from procedures.py (NumPy, Procedures 1-10),
certificates from pynauty, and for n <= 7 a brute-force canonical form (no nauty)."""
import sys, itertools, json, pynauty, numpy as np
import os as _os; sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'src'))
from posetmatrices import procedures as P

def cert_nauty(M):
    n = M.shape[0]
    down = M.sum(1); up = M.sum(0)
    keys = sorted(set(zip(down.tolist(), up.tolist())))
    cells = [set(v for v in range(n) if (down[v], up[v]) == k) for k in keys]
    adj = {i: [j for j in range(i) if M[i, j]] for i in range(n)}
    g = pynauty.Graph(n, directed=True, adjacency_dict=adj, vertex_coloring=cells)
    return (tuple(keys), tuple(len(c) for c in cells), pynauty.certificate(g))

def cert_brute(M):
    n = M.shape[0]
    key = [(int(M[v].sum()), int(M[:, v].sum())) for v in range(n)]
    groups = {}
    for v in range(n): groups.setdefault(key[v], []).append(v)
    order = sorted(groups)
    best = None
    for perms in itertools.product(*(itertools.permutations(groups[k]) for k in order)):
        lab = [v for p in perms for v in p]
        code = tuple(int(M[lab[a], lab[b]]) for a in range(n) for b in range(n))
        if best is None or code < best: best = code
    return (tuple(sorted(key)), best)

def main():
    rules = sys.argv[1].split(',') if len(sys.argv) > 1 else P.RULES
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    res = {}
    for rule in rules:
        _, lev = P.enumerate_operadic_posets([P.I2, P.C2], [P.I2, P.C2], rule, nmax - 2, workers=2, keep=True)
        rows = []
        for n, S in lev:
            mats = [P.from_signature(s, n) for s in S]
            cn = {cert_nauty(M) for M in mats}
            row = {"n": n, "labelled": len(mats), "classes_nauty": len(cn)}
            if n <= 7:
                row["classes_brute"] = len({cert_brute(M) for M in mats})
            conn = {cert_nauty(M) for M in mats if P.is_connected_poset(M)}
            sd = {cert_nauty(M) for M in mats if cert_nauty(P.compute_dual_poset_matrix(M)) == cert_nauty(M)}
            row.update(classes_conn=len(conn), classes_selfdual=len(sd))
            rows.append(row)
        res[rule] = rows
        print(rule, [(r['n'], r['classes_nauty'], r.get('classes_brute')) for r in rows], flush=True)
    json.dump(res, open('out/indep.json', 'w'), indent=1)

if __name__ == '__main__':
    main()
