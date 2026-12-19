"""Build iso_partial_tables.tex from partial/*.txt (pmpartial) and check the statements of the paper."""
import re, os, sys, json

HERE = os.path.dirname(os.path.abspath(__file__))
PD, SD, OD = (os.path.join(HERE, d) for d in ('partial', 'semi', 'out'))
MODELS = [('general', r'$\sqo$'), ('min', r'$\mino$'), ('max', r'$\maxo$'), ('boundary', r'$\bdo$'),
          ('a', '(a)'), ('b', '(b)'), ('c', '(c)'), ('d', '(d)'), ('e', '(e)'), ('f', '(f)'), ('g', '(g)'),
          ('all', r'$\PM(n)$')]


def load(path):
    res = {}
    if os.path.exists(path):
        for line in open(path):
            m = re.match(r'n=(\d+) (.*) time=', line)
            if m:
                res[int(m.group(1))] = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', m.group(2))}
    return res


P = {k: load(os.path.join(PD, k + '.txt')) for k, _ in MODELS}
S = {k: load(os.path.join(SD, k + '.txt')) for k, _ in MODELS if k != 'all'}
I = {k: load(os.path.join(OD, k + '.txt')) for k in ('general', 'min')}
fmt = lambda x: f'{x:,}'.replace(',', '\\,')
NMAX = max(n for d in P.values() for n in d)


def checks():
    small = [1, 1]                                    # small Schroeder numbers s_0, s_1, ...
    for m in range(2, 20):
        small.append(((6 * m - 3) * small[-1] - (m - 2) * small[-2]) // (m + 1))
    for r, d in P.items():
        for n, v in d.items():
            assert v['pDD_mismatch'] == 0, (r, n)
            for p in ('pSL', 'pSR', 'pDD', 'pSE'):
                assert v[p + '_any'] == v[p + '_all'], (r, n, p)          # isomorphism invariance
            for q in ('lab', 'any'):
                assert v['pSE_' + q] == v['pSL_' + q] + v['pSR_' + q] + v['pDD_' + q], (r, n, q)
            if r in S and n in S[r]:                                       # partial contains strict
                for p in ('SL', 'SR', 'DD'):
                    assert v['p' + p + '_lab'] >= S[r][n][p + '_lab'] and v['p' + p + '_any'] >= S[r][n][p + '_any']
    for x, y in (('c', 'd'), ('f', 'g'), ('min', 'max'), ('general', 'general'), ('all', 'all'), ('a', 'a'),
                 ('b', 'b'), ('e', 'e'), ('boundary', 'boundary')):
        for n in set(P[x]) & set(P[y]):
            for q in ('lab', 'any'):
                assert P[x][n]['pSL_' + q] == P[y][n]['pSR_' + q], (x, y, n, q)
    G = P['general']
    for n, v in G.items():                           # Theorem: Schroeder partial sums and disconnected classes
        assert v['disconnected'] == small[n - 1]
        assert v['pSL_lab'] == sum(small[j] for j in range(1, n - 1)), n
        assert v['pDD_lab'] == (small[n - 3] if n >= 4 else 0), n
        D = lambda k: I['general'][k]['classes'] - I['general'][k]['classes_conn']
        assert v['pSL_any'] == sum(D(k) for k in range(2, n)), n
        assert v['pDD_any'] == (D(n - 2) if n >= 4 else 0), n
    M = P['min']
    for n, v in M.items():                           # Minimal model
        if n >= 3:
            assert v['pSL_lab'] == v['pSL_any'] == n - 2, n                 # I_k + C_{n-k}
            assert v['pDD_lab'] == v['pDD_any'] == (1 if n >= 4 else 0), n  # [1] + I_{n-2} + [1]
        assert v['pSR_lab'] == G[n]['pSR_lab'], n
        assert v['pSR_lab'] == sum(M[k]['disconnected'] for k in range(2, n)), n
        assert v['pSR_any'] == G[n]['pSR_any'], n
    for n in range(3, NMAX + 1):                     # block models (a), (f), (g)
        if n in P['a']:
            assert P['a'][n]['pSL_lab'] == P['a'][n]['pSR_lab'] == 1 and P['a'][n]['pDD_lab'] == (n == 4), n
        if n in P['f']:
            assert P['f'][n]['pSL_lab'] == 1 and P['f'][n]['pDD_lab'] == 0, n
        for r in ('b', 'e'):
            if n in P[r]:
                assert P[r][n]['pSE_lab'] == 0, (r, n)
    A112 = [1, 1, 2, 5, 16, 63, 318, 2045, 16999, 183231]; A608 = [0, 1, 1, 3, 10, 44, 238, 1650, 14512, 163341]
    A = P['all']
    for n, v in A.items():                           # all poset matrices
        if n < 3: continue
        assert v['pSL_any'] == sum(A112[k] - A608[k] for k in range(2, n)), n
        assert v['pSL_lab'] == sum(A[k]['disconnected'] for k in range(2, n)), n
        assert v['pDD_any'] == (A112[n - 2] - A608[n - 2] if n >= 4 else 0), n
        assert v['pDD_lab'] == (A[n - 2]['disconnected'] if n >= 4 else 0), n
    ind = json.load(open(os.path.join(PD, 'indep_partial.json')))
    nm = {'minimal': 'min', 'maximal': 'max'}
    cnt = 0
    for key, row in ind.items():
        rule, n = key.split('/'); r = nm.get(rule, rule); n = int(n)
        for p, (lab, anyc, allc) in row.items():
            assert (P[r][n][p + '_lab'], P[r][n][p + '_any'], P[r][n][p + '_all']) == (lab, anyc, allc), (r, n, p)
            cnt += 1
    print('all partial checks passed;', cnt, 'independent comparisons', file=sys.stderr)


def table(field, caption, label):
    lines = [r'\begin{table}[ht]', r'\centering\scriptsize', r'\setlength{\tabcolsep}{2.6pt}',
             r'\caption{' + caption + '}', r'\label{' + label + '}',
             r'\begin{tabular}{@{}r' + 'r' * len(MODELS) + '@{}}', r'\toprule',
             '$n$ & ' + ' & '.join(t for _, t in MODELS) + r'\\', r'\midrule']
    for n in range(3, NMAX + 1):
        row = [str(n)] + [fmt(P[k][n][field]) if n in P[k] else '--' for k, _ in MODELS]
        lines.append(' & '.join(row) + r'\\')
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}', '']
    return '\n'.join(lines)


if __name__ == '__main__':
    checks()
    T = []
    for p, name in (('pSL', 'partial semi-left dualizable'), ('pSR', 'partial semi-right dualizable'),
                    ('pDD', 'partial double dualizable'), ('pSE', 'partial semi-equidualizable')):
        T.append(table(p + '_lab', f'Labelled number of {name} members of $\\gen_n(\\circ)$, and of $\\PM(n)$.',
                       'tab:' + p + '-lab'))
        T.append(table(p + '_any', f'Number of isomorphism classes of {name} members of $\\gen_n(\\circ)$, and of '
                       f'$\\PM(n)$.', 'tab:' + p + '-unl'))
    sys.stdout.write('\n'.join(T))
