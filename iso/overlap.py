import sys, pynauty
import os as _os; sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'src')); sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from posetmatrices import procedures as P
from indep_check import cert_nauty
def classes(rule, n):
    _, lev = P.enumerate_operadic_posets([P.I2, P.C2], [P.I2, P.C2], rule, n - 2, workers=1, keep=True)
    return {cert_nauty(P.from_signature(s, n)) for s in lev[-1][1]}
for n in range(3, 10):
    g, mi, ma = classes('general', n), classes('minimal', n), classes('maximal', n)
    print(f"n={n}: |gen|={len(g)} |min|={len(mi)} |max|={len(ma)} |gen&min|={len(g & mi)} |gen&max|={len(g & ma)} |min&max|={len(mi & ma)} |all3|={len(g & mi & ma)}", flush=True)
