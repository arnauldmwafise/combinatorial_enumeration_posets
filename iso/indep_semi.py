"""Independent check of the unlabelled semi-equidualizable counts: repository Procedures 15-17 (NumPy) for the
labelled tests, pynauty certificates for the classes, brute-force canonical form for n <= 7."""
import sys, json
import os as _os; sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'src'))
from posetmatrices import procedures as P
from indep_check import cert_nauty, cert_brute

def main():
    rules = sys.argv[1].split(','); nmax = int(sys.argv[2]); out = {}
    tests = {'SL': P.is_semi_left_dualizable, 'SR': P.is_semi_right_dualizable, 'DD': P.is_double_dualizable_poset}
    for rule in rules:
        _, lev = P.enumerate_operadic_posets([P.I2, P.C2], [P.I2, P.C2], rule, nmax - 2, workers=1, keep=True)
        for n, S in lev:
            if n < 4: continue
            mats = [P.from_signature(s, n) for s in S]
            certs = [cert_nauty(M) for M in mats]
            if n <= 7:
                cb = [cert_brute(M) for M in mats]
                assert len(set(cb)) == len(set(certs)) == len(set(zip(cb, certs)))
            row = {}
            flags = {p: [bool(f(M)) for M in mats] for p, f in tests.items()}
            flags['SE'] = [a or b or c for a, b, c in zip(flags['SL'], flags['SR'], flags['DD'])]
            for p, fl in flags.items():
                anyc = {c for c, f in zip(certs, fl) if f}
                bad = {c for c, f in zip(certs, fl) if not f and c in anyc}
                row[p] = (sum(fl), len(anyc), len(anyc) - len(bad))
            out[f'{rule}/{n}'] = row
            print(rule, n, row, flush=True)
    json.dump(out, open('semi/indep_semi.json', 'w'), indent=1)

if __name__ == '__main__':
    main()
