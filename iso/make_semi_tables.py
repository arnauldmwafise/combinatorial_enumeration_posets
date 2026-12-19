"""Build iso_semi_tables.tex from semi/*.txt (pmsemi) and out/*.txt (pmiso); check the stated results."""
import re, os, sys, json

HERE = os.path.dirname(os.path.abspath(__file__))
SEMI, OUT = os.path.join(HERE, 'semi'), os.path.join(HERE, 'out')


def load(path):
    res = {}
    if os.path.exists(path):
        for line in open(path):
            m = re.match(r'n=(\d+) (.*) time=', line)
            if m:
                res[int(m.group(1))] = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', m.group(2))}
    return res


S = {r: load(os.path.join(SEMI, r + '.txt')) for r in ['general', 'min', 'max', 'boundary', 'a', 'b', 'c', 'd', 'e', 'f', 'g']}
I = {r: load(os.path.join(OUT, r + '.txt')) for r in ['general', 'min']}
fmt = lambda x: f'{x:,}'.replace(',', '\\,')

# labelled sequences of the companion paper, n = 1..10
PAPER = {('general', 'SR'): [0, 0, 0, 2, 10, 52, 238, 1130, 5364, 26112],
         ('general', 'SL'): [0, 0, 0, 2, 10, 52, 238, 1130, 5364, 26112],
         ('min', 'SR'): [0, 0, 0, 2, 10, 52, 237, 1129, 5365, 26120],
         ('max', 'SL'): [0, 0, 0, 2, 10, 52, 237, 1129, 5365, 26120],
         ('general', 'DD'): [0, 0, 0, 0, 2, 8, 42, 186, 892, 4234],
         ('c', 'SR'): [0, 0, 0, 1, 3, 11, 33, 107, 335, 1077], ('c', 'SL'): [0, 0, 0, 0, 1, 3, 13, 45, 155, 509],
         ('d', 'SR'): [0, 0, 0, 0, 1, 3, 13, 45, 155, 509], ('d', 'SL'): [0, 0, 0, 1, 3, 11, 33, 107, 335, 1077],
         ('f', 'SR'): [0, 0, 0, 0, 1, 5, 23, 83, 295, 1009], ('g', 'SL'): [0, 0, 0, 0, 1, 5, 23, 83, 295, 1009]}


def checks():
    for (r, p), seq in PAPER.items():
        for n in range(2, 11):
            assert S[r][n][p + '_lab'] == seq[n - 1], (r, p, n)
    for r in ['boundary', 'a', 'b', 'e']:
        assert all(v['SE_lab'] == 0 for v in S[r].values()), r
    for r in ['a', 'b', 'c', 'd', 'e', 'f', 'g', 'boundary']:
        assert all(v['DD_lab'] == 0 for v in S[r].values()), r
    for r, d in S.items():                                     # Lemma (iii): disjoint kinds
        for n, v in d.items():
            for q in ('lab', 'any', 'all'):
                assert v['SE_' + q] == v['SL_' + q] + v['SR_' + q] + v['DD_' + q], (r, n, q)
            for p in ('SL', 'SR'):
                assert v[p + '_iso'] <= v[p + '_all'] <= v[p + '_any'] <= v[p + '_lab'], (r, n, p)
    for x, y in (('c', 'd'), ('f', 'g'), ('min', 'max'), ('general', 'general')):   # duality exchanges SL, SR
        for n in set(S[x]) & set(S[y]):
            for q in ('lab', 'any', 'all', 'iso'):
                assert S[x][n]['SL_' + q] == S[y][n]['SR_' + q] and S[x][n]['SR_' + q] == S[y][n]['SL_' + q], (x, y, n, q)
    # Theorem semigen: DD counts = increments of SL counts; g_k from the self-dual class counts of pmiso
    G = S['general']
    for n in G:
        if n >= 4 and n - 1 in G and n - 2 in G:
            for q in ('any', 'all'):
                assert G[n]['DD_' + q] == G[n - 1]['SL_' + q] - G[n - 2]['SL_' + q], (n, q)
    for r in ('general', 'min'):
        key = 'SL_iso' if r == 'general' else 'SR_iso'
        for n in S[r]:
            if n - 1 in S[r]:
                k = n - 1
                Dk = I[r][k]['classes'] - I[r][k]['classes_conn']
                gk = Dk - (I[r][k]['classes_selfdual'] - I[r][k]['classes_selfdual_conn'])
                assert S[r][n][key] - S[r][n - 1][key] == gk, (r, n)
    for n in G:
        if n >= 4:
            assert G[n]['DD_iso'] == g_of('general', n - 2), n
    for r, d in S.items():
        if r != 'general':
            print('DD_iso', r, [v['DD_iso'] for v in d.values()], file=sys.stderr)
    # independent Python check (n <= 9)
    ind = json.load(open(os.path.join(SEMI, 'indep_semi.json')))
    nm = {'minimal': 'min', 'maximal': 'max'}
    cnt = 0
    for key, row in ind.items():
        rule, n = key.split('/'); r = nm.get(rule, rule); n = int(n)
        assert n in S[r], ('missing', r, n)
        for p, (lab, anyc, allc) in row.items():
            assert (S[r][n][p + '_lab'], S[r][n][p + '_any'], S[r][n][p + '_all']) == (lab, anyc, allc), (r, n, p)
            cnt += 1
    print('all semi checks passed;', cnt, 'independent comparisons', file=sys.stderr)


def tab(label, caption, cols, rows):
    out = [r'\begin{table}[ht]', r'\centering\scriptsize', r'\setlength{\tabcolsep}{3.5pt}',
           r'\caption{' + caption + '}', r'\label{' + label + '}',
           r'\begin{tabular}{@{}' + 'r' * len(cols) + '@{}}', r'\toprule', ' & '.join(cols) + r'\\', r'\midrule']
    out += [' & '.join(x if isinstance(x, str) else fmt(x) for x in row) + r'\\' for row in rows]
    out += [r'\bottomrule', r'\end{tabular}', r'\end{table}', '']
    return '\n'.join(out)


def g_of(r, k):
    d = I[r][k]
    return (d['classes'] - d['classes_conn']) - (d['classes_selfdual'] - d['classes_selfdual_conn'])


def main():
    checks()
    G = S['general']
    rows = []
    for n in sorted(G):
        if n < 4: continue
        v = G[n]
        ddiso = v['DD_iso']
        rows.append([str(n), v['SL_lab'], v['SL_any'], v['SL_all'], v['SL_iso'],
                     v['DD_lab'], v['DD_any'], v['DD_all'], ddiso, v['SE_lab'], v['SE_any'], v['SE_all'],
                     v['SL_iso'] + v['SR_iso'] + ddiso])
    parts = [tab('tab:semi-gen',
                 r'General Composition Model: labelled count (lab.) and the unlabelled counts $\cl^X_n$, $\bar\cl^X_n$, '
                 r'$\hat\cl^X_n$ for $X=$ SL, DD and SE. The SR counts equal the SL counts (\cref{thm:semigen}). '
                 r'Every column is computed directly.',
                 ['$n$', 'SL lab.', r'$\cl^{\mathrm{SL}}$', r'$\bar\cl^{\mathrm{SL}}$', r'$\hat\cl^{\mathrm{SL}}$',
                  'DD lab.', r'$\cl^{\mathrm{DD}}$', r'$\bar\cl^{\mathrm{DD}}$', r'$\hat\cl^{\mathrm{DD}}$',
                  'SE lab.', r'$\cl^{\mathrm{SE}}$', r'$\bar\cl^{\mathrm{SE}}$', r'$\hat\cl^{\mathrm{SE}}$'], rows)]
    M = S['min']
    rows = [[str(n), M[n]['SR_lab'], M[n]['SR_any'], M[n]['SR_all'], M[n]['SR_iso']] for n in sorted(M) if n >= 4]
    parts.append(tab('tab:semi-min',
                     r'Minimal Variant Model, semi-right dualizable (= semi-equidualizable) members; the Maximal Variant '
                     r'Model has the same numbers of semi-left dualizable members.',
                     ['$n$', 'SR lab.', r'$\cl^{\mathrm{SR}}$', r'$\bar\cl^{\mathrm{SR}}$', r'$\hat\cl^{\mathrm{SR}}$'], rows))
    C, F = S['c'], S['f']
    rows = [[str(n), C[n]['SR_lab'], C[n]['SR_any'], C[n]['SR_all'], C[n]['SR_iso'],
             C[n]['SL_lab'], C[n]['SL_any'], C[n]['SL_all'], C[n]['SL_iso'],
             F[n]['SR_lab'], F[n]['SR_any'], F[n]['SR_all'], F[n]['SR_iso']] for n in sorted(C) if n >= 4]
    parts.append(tab('tab:semi-block',
                     r'Block models. Columns 2--9: Predecessor Dominant Model (c); the Successor Dominant Model (d) has '
                     r'the SR and SL columns exchanged. Columns 10--13: SR members of the Successor Dominant Detached '
                     r'Model (f), which has no SL members; (g) has these numbers as SL counts and no SR members.',
                     ['$n$', '(c) SR lab.', r'$\cl^{\mathrm{SR}}$', r'$\bar\cl^{\mathrm{SR}}$', r'$\hat\cl^{\mathrm{SR}}$',
                      'SL lab.', r'$\cl^{\mathrm{SL}}$', r'$\bar\cl^{\mathrm{SL}}$', r'$\hat\cl^{\mathrm{SL}}$',
                      '(f) SR lab.', r'$\cl^{\mathrm{SR}}$', r'$\bar\cl^{\mathrm{SR}}$', r'$\hat\cl^{\mathrm{SR}}$'], rows))
    rows = []
    for k in range(2, max(G)):
        if k + 1 not in G or k not in G: continue
        e = G[k + 1]['SL_any'] - G[k]['SL_any']; f = G[k + 1]['SL_all'] - G[k]['SL_all']
        em = M[k + 1]['SR_any'] - M[k]['SR_any']; fm = M[k + 1]['SR_all'] - M[k]['SR_all']
        D = I['general'][k]['classes'] - I['general'][k]['classes_conn']
        rows.append([str(k), D, e, f, g_of('general', k), em, fm, g_of('min', k)])
    parts.append(tab('tab:semi-ef',
                     r'The numbers of disconnected classes of order $k$ that admit an SL core: $D_k$ disconnected classes; '
                     r'$e_k$, $f_k$, $g_k$ as in \cref{thm:semigen}, and $e^{\mino}_k$, $f^{\mino}_k$, $g^{\mino}_k$ as in '
                     r'\cref{prop:semimin}.',
                     ['$k$', '$D_k$', '$e_k$', '$f_k$', '$g_k$', r'$e^{\mino}_k$', r'$f^{\mino}_k$', r'$g^{\mino}_k$'], rows))
    sys.stdout.write('\n'.join(parts))


if __name__ == '__main__':
    main()
