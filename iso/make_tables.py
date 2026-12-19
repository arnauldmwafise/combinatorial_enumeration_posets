"""Build iso_tables.tex from the outputs of pmiso in out/."""
import re, os, sys

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out')
MODELS = [('general', r'$\sqo$'), ('min', r'$\mino$'), ('max', r'$\maxo$'), ('boundary', r'$\bdo$'),
          ('a', '(a)'), ('b', '(b)'), ('c', '(c)'), ('d', '(d)'), ('e', '(e)'), ('f', '(f)'), ('g', '(g)')]
FIELDS = ['labelled', 'labelled_conn', 'classes', 'classes_conn', 'classes_selfdual', 'classes_selfdual_conn']


def load(name):
    path = os.path.join(OUT, name + '.txt')
    res = {}
    if not os.path.exists(path):
        return res
    for line in open(path):
        m = re.match(r'n=(\d+) (.*) time=', line)
        if m:
            res[int(m.group(1))] = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', m.group(2))}
    return res


data = {k: load(k) for k, _ in MODELS}
NMAX = max(n for d in data.values() for n in d)


def fmt(x):
    s = f'{x:,}'.replace(',', '\\,')
    return s


def table(field, caption, label):
    cols = 'r' * len(MODELS)
    lines = [r'\begin{table}[ht]', r'\centering\scriptsize', r'\setlength{\tabcolsep}{3.2pt}',
             r'\caption{' + caption + '}', r'\label{' + label + '}',
             r'\begin{tabular}{@{}r' + cols + '@{}}', r'\toprule',
             '$n$ & ' + ' & '.join(t for _, t in MODELS) + r'\\', r'\midrule']
    for n in range(2, NMAX + 1):
        row = [str(n)]
        for k, _ in MODELS:
            row.append(fmt(data[k][n][field]) if n in data[k] else '--')
        lines.append(' & '.join(row) + r'\\')
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}', '']
    return '\n'.join(lines)


def ratio_table():
    lines = [r'\begin{table}[ht]', r'\centering\scriptsize', r'\setlength{\tabcolsep}{3.2pt}',
             r'\caption{Average number of labellings per isomorphism class, $|\gen_n(\circ)|/\cl_n(\circ)$.}',
             r'\label{tab:ratio}', r'\begin{tabular}{@{}r' + 'r' * len(MODELS) + '@{}}', r'\toprule',
             '$n$ & ' + ' & '.join(t for _, t in MODELS) + r'\\', r'\midrule']
    for n in range(4, NMAX + 1, 2):
        row = [str(n)]
        for k, _ in MODELS:
            d = data[k].get(n)
            row.append(f"{d['labelled'] / d['classes']:.2f}" if d else '--')
        lines.append(' & '.join(row) + r'\\')
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}', '']
    return '\n'.join(lines)


def calib_table():
    d = load('all9')
    known = {9: (116473461, 183231, 163341, 1521)}
    lines = []
    if 9 in d:
        r = d[9]
        k = known[9]
        ok = (r["labelled"], r["classes"], r["classes_conn"], r["classes_selfdual"]) == k
        lines = [r'\begin{table}[ht]', r'\centering\small',
                 r'\caption{Calibration of \texttt{pmiso} on all poset matrices of order $9$.}', r'\label{tab:calib}',
                 r'\begin{tabular}{@{}lrrl@{}}', r'\toprule', r'quantity & computed & OEIS & entry\\', r'\midrule',
                 f"naturally labelled posets & {fmt(r['labelled'])} & {fmt(k[0])} & A006455\\\\",
                 f"unlabelled posets & {fmt(r['classes'])} & {fmt(k[1])} & A000112\\\\",
                 f"unlabelled connected posets & {fmt(r['classes_conn'])} & {fmt(k[2])} & A000608\\\\",
                 f"unlabelled posets $\\iso$ their dual & {fmt(r["classes_selfdual"])} & {fmt(k[3])} & A133983\\\\",
                 r'\bottomrule', r'\end{tabular}', r'\end{table}', '']
        print('calibration n=9 matches OEIS:', ok, file=sys.stderr)
    return '\n'.join(lines)


def overlap_table():
    path = os.path.join(OUT, 'overlap.txt')
    rows = []
    for line in open(path):
        m = dict((k, int(v)) for k, v in re.findall(r'\|?(\w+(?:&\w+)?)\|?=(\d+)', line))
        n = int(re.match(r'n=(\d+)', line).group(1))
        rows.append((n, m))
    lines = [r'\begin{table}[ht]', r'\centering\small',
             r'\caption{Numbers of isomorphism classes common to the General, Minimal and Maximal models. '
             r'The three models have the same number $\cl_n$ of classes (\cref{thm:min}).}',
             r'\label{tab:overlap}', r'\begin{tabular}{@{}rrrrrr@{}}', r'\toprule',
             r'$n$ & $\cl_n$ & $\sqo\cap\mino$ & $\sqo\cap\maxo$ & $\mino\cap\maxo$ & all three\\', r'\midrule']
    for n, m in rows:
        lines.append(f"{n} & {fmt(m['gen'])} & {fmt(m['gen&min'])} & {fmt(m['gen&max'])} & "
                     f"{fmt(m['min&max'])} & {fmt(m['all3'])}\\\\")
    lines += [r'\bottomrule', r'\end{tabular}', r'\end{table}', '']
    return '\n'.join(lines)


def checks():
    """Consistency checks that the paper states; abort if one fails."""
    fib = [0, 1]
    while len(fib) < 40:
        fib.append(fib[-1] + fib[-2])
    A003430 = [1, 1, 2, 5, 15, 48, 167, 602, 2256, 8660, 33958, 135292, 546422, 2231462]
    A007453 = [1, 1, 1, 3, 9, 30, 103, 375, 1400, 5380, 21073, 83950, 338878, 1383576]
    for n, r in data['a'].items():
        m = n // 2
        assert r['classes'] == fib[n + 1] == r['labelled']
        assert n < 3 or r['classes_conn'] == r['classes']
        assert r['classes_selfdual'] == (fib[m + 2] if n % 2 == 0 else fib[m + 1])
    for n, r in data['e'].items():
        assert r['classes'] == n // 2 + 1 == r['classes_selfdual']
        assert n < 3 or r['classes_conn'] == 0
    for n, r in data['b'].items():
        assert n < 3 or r['classes_conn'] == 0
    for x, y in (('c', 'd'), ('f', 'g'), ('min', 'max')):
        for n in set(data[x]) & set(data[y]):
            for f in FIELDS:
                assert data[x][n][f] == data[y][n][f], (x, y, n, f)
    for k in ('general', 'min', 'max'):
        for n, r in data[k].items():
            assert r['classes'] == A003430[n], (k, n)
            assert r['classes_conn'] == A007453[n], (k, n)
    for k in ('c', 'd', 'f', 'g'):
        for n, r in data[k].items():
            if n < len(A003430):
                assert r['classes'] <= A003430[n]
    print('all consistency checks passed; NMAX =', NMAX, file=sys.stderr)


if __name__ == '__main__':
    checks()
    parts = [table('classes', r'Number $\cl_n(\circ)$ of isomorphism classes in $\gen_n(\circ)$.', 'tab:classes'),
             table('classes_conn', r'Number $\cl^{\mathrm c}_n(\circ)$ of connected isomorphism classes.', 'tab:conn'),
             table('classes_selfdual', r'Number $\cl^{\mathrm{sd}}_n(\circ)$ of classes isomorphic to their dual.',
                   'tab:sd'),
             table('classes_selfdual_conn', r'Number of connected classes isomorphic to their dual.', 'tab:sdc'),
             table('labelled', r'Number $|\gen_n(\circ)|$ of labelled members, from~\cite{Mw26}, recomputed by '
                   r'\texttt{pmiso}.', 'tab:labelled'),
             ratio_table(), calib_table(), overlap_table()]
    sys.stdout.write('\n'.join(parts))
