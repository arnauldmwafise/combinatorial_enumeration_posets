"""Check every closed form of the paper against independently enumerated data.

Data lines have the form 'n=.. total=.. connected=.. selfdual=.. selfdual_conn=..'
(produced by gen.c = Method A and rs.c = Method B).  Formulas are expanded with
exact rational arithmetic (sympy).  Exit status 0 iff every check passes.
"""
import re, sys, os
import sympy as sp

x = sp.symbols('x')
D = 1 - 6*x + x**2
F = (1 - x - sp.sqrt(D))/2           # sum r_{n-1} x^n   (large Schroeder)
s = (1 + x - sp.sqrt(D))/4           # sum s_n x^n       (little Schroeder)
NMAX = 30

def coeffs(expr, lo=1, hi=NMAX):
    ser = sp.series(expr, x, 0, hi + 1).removeO()
    return {n: int(ser.coeff(x, n)) for n in range(lo, hi + 1)}

def load(path):
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        m = re.match(r'n=(\d+)\s+(.*)', line)
        if not m:
            continue
        n = int(m.group(1))
        out[n] = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', m.group(2))}
    return out

failures = 0
def check(name, formula, data, key, nlo=2):
    global failures
    ok = True; used = []
    for n, row in sorted(data.items()):
        if n < nlo or key not in row:
            continue
        used.append(n)
        if formula.get(n) != row[key]:
            ok = False
            print(f"   MISMATCH {name} at n={n}: formula {formula.get(n)} vs data {row[key]}")
    status = 'ok ' if ok else 'FAIL'
    if not ok:
        failures += 1
    rng = f"n={min(used)}..{max(used)}" if used else "no data"
    print(f"[{status}] {name:55s} ({rng})")

DATA = sys.argv[1] if len(sys.argv) > 1 else 'data'
A = {op: load(f'{DATA}/A_{op}.txt') for op in 'general min max boundary a b c d e f g'.split()}
B = {op: load(f'{DATA}/B_{op}15.txt') for op in 'general min'.split()}
Aconn_b = load(f'{DATA}/A_boundary_conn.txt')

# ---------------- general (square) family -------------------------------
tot = coeffs(F); con = coeffs(s)
sym = coeffs((1 + x)*F.subs(x, x**2)/x**2 - 1)
symc = coeffs((1 + x)*s.subs(x, x**2)/x**2 - 1)
for src, d in (('A', A['general']), ('B', B['general'])):
    check(f'general total = r(n-1)        [{src}]', tot, d, 'total')
    check(f'general connected = s(n)      [{src}]', con, d, 'connected', 3)
    check(f'general selfdual = r(floor(n/2)) [{src}]', sym, d, 'selfdual')
    check(f'general selfdual&conn = s(floor(n/2)+1) [{src}]', symc, d, 'selfdual_conn')
# ---------------- min / max ----------------------------------------------
for op in ('min', 'max'):
    check(f'{op} total = r(n-1)', tot, A[op], 'total')
    check(f'{op} connected = s(n)', con, A[op], 'connected', 3)
for src, d in (('A', A['min']), ('B', B['min'])):
    sc = {n: (2**((n-1)//2) - 1 if n % 2 else 3*2**(n//2 - 1) - 2) for n in range(2, NMAX+1)}
    check(f'min selfdual&conn (conjectural closed form) [{src}]', sc, d, 'selfdual_conn')
# ---------------- boundary ------------------------------------------------
bcon = coeffs(x*F)
btot = coeffs(1/(1 - x - x*F) - 1)
btot2 = coeffs(4*x/(3 - 5*x + sp.sqrt(D)))
assert btot == btot2, 'identity 1/(1-x-xF)-1 = 4x/(3-5x+sqrt D) failed'
check('boundary total = 4x/(3-5x+sqrt(1-6x+x^2))', btot, A['boundary'], 'total')
check('boundary connected = r(n-2)', bcon, A['boundary'], 'connected', 3)
check('boundary connected (conn. init) = r(n-2)', bcon, Aconn_b, 'total')
c_ = x + x*F; cs_ = x + F.subs(x, x**2)
bsym = coeffs((c_.subs(x, x**2) + cs_)/(1 - c_.subs(x, x**2)) - x)
bsymc = coeffs(F.subs(x, x**2))
check('boundary selfdual&conn = r(m-1) at n=2m (Theorem 3.4)', bsymc, A['boundary'], 'selfdual_conn', 3)
check('boundary selfdual (palindromic components)', bsym, A['boundary'], 'selfdual')
# ---------------- Theorem 1 (a), (e) -------------------------------------
fib = coeffs(x/(1 - x - x**2))                     # F_n
fibtot = {n: fib[n+1] for n in range(1, NMAX)}
fibsym = {n: (fib[n//2 + 2] if n % 2 == 0 else fib[(n-1)//2 + 1]) for n in range(2, NMAX - 2)}
for op in 'ae':
    check(f'({op}) total = F(n+1)', fibtot, A[op], 'total')
    check(f'({op}) selfdual = F(m+2) / F(m+1)', fibsym, A[op], 'selfdual')
# ---------------- right-growth of the square family ----------------------
rg = coeffs(2*x**2*(1 - x)/(1 - 4*x + 2*x**2))
print('       right-growth general (caterpillars):', [rg[n] for n in range(2, 11)])

print('\nall checks passed' if failures == 0 else f'\n{failures} check(s) FAILED')
sys.exit(1 if failures else 0)
