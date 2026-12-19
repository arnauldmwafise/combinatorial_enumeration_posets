"""Independent check of the partial counts: NumPy tests written from the definitions, repository generator,
pynauty certificates (and brute-force canonical forms for n <= 7)."""
import sys, json
import numpy as np
import os as _os; sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'src'))
from posetmatrices import procedures as P
from indep_check import cert_nauty, cert_brute

def dL(M):
    n = len(M); d = 0
    while d < n and M[n - 1 - d, :n - d].all(): d += 1
    return d
def dR(M):
    n = len(M); d = 0
    while d < n and M[d:, d].all(): d += 1
    return d
def p_sl(M):
    n = len(M); d = dL(M)
    return 0 < d < n and not P.is_connected_poset(M[:n - d, :n - d])
def p_sr(M):
    n = len(M); d = dR(M)
    return 0 < d < n and not P.is_connected_poset(M[d:, d:])
def p_dd(M):
    n = len(M)
    if n < 3 or not np.array_equal(M[-1, :], M[:, 0][::-1]): return False
    if len(P.get_maximal_elements(M)) != len(P.get_minimal_elements(M)): return False
    TL, BR = M[:n - 1, :n - 1], M[1:, 1:]
    if not (p_sr(TL) and p_sl(BR)): return False
    r, l = dR(TL), dL(BR)
    return np.array_equal(TL[r:, r:], BR[:n - 1 - l, :n - 1 - l])

def main():
    rules = sys.argv[1].split(','); nmax = int(sys.argv[2]); out = {}
    for rule in rules:
        _, lev = P.enumerate_operadic_posets([P.I2, P.C2], [P.I2, P.C2], rule, nmax - 2, workers=1, keep=True)
        for n, S in lev:
            if n < 3: continue
            mats = [P.from_signature(s, n) for s in S]
            certs = [cert_nauty(M) for M in mats]
            if n <= 7:
                cb = [cert_brute(M) for M in mats]
                assert len(set(cb)) == len(set(certs)) == len(set(zip(cb, certs)))
            fl = {'pSL': [p_sl(M) for M in mats], 'pSR': [p_sr(M) for M in mats], 'pDD': [p_dd(M) for M in mats]}
            fl['pSE'] = [a or b or c for a, b, c in zip(fl['pSL'], fl['pSR'], fl['pDD'])]
            row = {}
            for p, f in fl.items():
                anyc = {c for c, x in zip(certs, f) if x}
                bad = {c for c, x in zip(certs, f) if not x and c in anyc}
                row[p] = (sum(f), len(anyc), len(anyc) - len(bad))
            out[f'{rule}/{n}'] = row
            print(rule, n, row, flush=True)
    json.dump(out, open('partial/indep_partial.json', 'w'), indent=1)

if __name__ == '__main__':
    main()
