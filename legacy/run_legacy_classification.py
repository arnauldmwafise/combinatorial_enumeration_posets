"""Run the first-release notebook code (PosetOperad / PosetProcessor, extracted verbatim into
nbcode.py) and record the classification statistics of Section 3 for n <= 10.
The Successor Dominant Detached Model (f) and the Predecessor Dominant Detached Model (g) of Theorem 1 of the
EJC paper are added in the same style.

usage (from legacy/): python3 run_legacy_classification.py OPS DEPTH OUT.json
    e.g. python3 run_legacy_classification.py general,minimal,maximal,boundary,total,isolated,pred_dominant,succ_dominant,fully_isolated,f,g 8 out.json"""
import sys, json, time
import numpy as np
from multiprocessing import Pool
from nbcode import PosetOperad, PosetProcessor as PP

I2 = np.array([[1, 0], [0, 1]], dtype='int64')
C2 = np.array([[1, 0], [1, 1]], dtype='int64')


def compose(l_sig, r_sig, p, q, op):
    if op in ('f', 'g'):
        l_mat = PosetOperad.bits_to_matrix(l_sig, p)
        r_mat = PosetOperad.bits_to_matrix(r_sig, q)
        out = []
        for i in range(1, p + 1):
            idx = i - 1
            A11 = l_mat[:idx, :idx]; A21 = l_mat[i:, i:]
            y1 = np.zeros((idx, q + p - i), dtype='int64'); y2 = np.zeros((q, p - i), dtype='int64')
            X = np.zeros((p - i, idx), dtype='int64')
            if op == 'f':   # P<i + (Q (+) P>i): U = O, V = J, X = O
                U = np.zeros((q, idx), dtype='int64'); V = np.ones((p - i, q), dtype='int64')
            else:           # (P<i (+) Q) + P>i: U = J, V = O, X = O
                U = np.ones((q, idx), dtype='int64'); V = np.zeros((p - i, q), dtype='int64')
            M = np.block([[A11, y1], [U, r_mat, y2], [X, V, A21]])
            out.append(PosetOperad.matrix_to_bits(M))
        return out
    return PosetOperad.generate_compositions_bitpacked(l_sig, r_sig, p, q, op)


def metrics(args):
    sig, n = args
    M = PosetOperad.bits_to_matrix(sig, n)
    d = PP.extract_metrics_bundle(M)
    d['valid'] = bool(PP.validate_poset_matrix(M))
    return d


KEYS = ["total", "valid", "connected", "disconnected", "self_dual", "non_self_dual",
        "semi_right", "semi_left", "double_dual", "extended_semi_equidual",
        "ordinal_sum_decomposable", "direct_sum_decomposable"]


def run(op, init, depth, pool):
    left = [C2] if init == 'chain' else [I2, C2]
    right = [I2, C2]
    cur = {PosetOperad.matrix_to_bits(m) for m in left}
    ins = [PosetOperad.matrix_to_bits(m) for m in right]
    p, q = 2, 2
    rows = []
    for step in range(depth):
        t0 = time.time()
        new = set()
        for r in ins:
            for l in cur:
                new.update(compose(l, r, p, q, op))
        cur = new
        p = p + q - 1
        ms = pool.map(metrics, [(s, p) for s in cur], chunksize=2000)
        row = {"n": p, "total": len(ms)}
        for k in KEYS[1:]:
            row[k] = sum(1 for m in ms if m[k])
        row["sec"] = round(time.time() - t0, 1)
        rows.append(row)
        print(op, init, row, flush=True)
    return rows


if __name__ == '__main__':
    ops = sys.argv[1].split(',')
    depth = int(sys.argv[2])
    out = sys.argv[3]
    try:
        res = json.load(open(out))
    except Exception:
        res = {}
    with Pool(2) as pool:
        for op in ops:
            for init in ('both', 'chain'):
                key = f"{op}/{init}"
                if key in res and len(res[key]) >= depth:
                    continue
                res[key] = run(op, init, depth, pool)
                json.dump(res, open(out, 'w'), indent=1)
