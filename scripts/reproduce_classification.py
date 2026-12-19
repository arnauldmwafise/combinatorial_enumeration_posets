"""Recompute the classification statistics of Section 3 (and the family sizes of Section 2) with
Procedures 1-23 (src/posetmatrices/procedures.py), for all eleven compositions and both
initialisations (2.8) and (2.12).

usage: PYTHONPATH=src python3 scripts/reproduce_classification.py [NMAX=10] [out=data/classification.json]
"""
import json
import sys
from multiprocessing import Pool

from posetmatrices import procedures as P


def classify(args):
    sig, n = args
    M = P.from_signature(sig, n)
    return {k: bool(f(M)) for k, f in P.CLASSIFIERS.items()}


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    out = sys.argv[2] if len(sys.argv) > 2 else "data/classification.json"
    res = {}
    with Pool() as pool:
        for rule in P.RULES:
            for init, left in (("aggregated", [P.I2, P.C2]), ("connected_init", [P.C2])):
                _, levels = P.enumerate_operadic_posets(left, [P.I2, P.C2], rule, nmax - 2, keep=True)
                rows = []
                for n, S in levels:
                    cls = pool.map(classify, [(s, n) for s in S], chunksize=1000)
                    row = {"n": n, "total": len(cls)}
                    for k in P.CLASSIFIERS:
                        row[k] = sum(c[k] for c in cls)
                    rows.append(row)
                    print(P.MODEL_NAMES[rule], init, row, flush=True)
                res[f"{rule}/{init}"] = rows
                res.setdefault("_model_names", P.MODEL_NAMES)
                json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
