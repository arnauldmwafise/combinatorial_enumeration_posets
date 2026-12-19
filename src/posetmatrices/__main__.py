"""Command line interface:  python -m posetmatrices <command> ...

  count RULE N [--init connected] [--stats a,b,...]   enumerate G_n (Python, small n)
  formula RULE N                                     values of the proved closed forms
  list RULE n                                        print the members of G_n (cover relations)
  rules                                              print the table of rules and duals
"""
from __future__ import annotations

import argparse
import sys

from . import formulas, statistics
from .generate import left_growth
from .matrices import cover_relations, to_string
from .rules import DESCRIPTION, DUAL, OPERADIC, RULES


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="python -m posetmatrices", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("count")
    c.add_argument("rule", choices=RULES)
    c.add_argument("N", type=int)
    c.add_argument("--init", default="all", choices=["all", "connected"])
    c.add_argument("--stats", default="total,connected,selfdual,selfdual_conn")
    f = sub.add_parser("formula")
    f.add_argument("rule", choices=["general", "min", "max", "boundary", "a", "e"])
    f.add_argument("N", type=int)
    l = sub.add_parser("list")
    l.add_argument("rule", choices=RULES)
    l.add_argument("n", type=int)
    l.add_argument("--init", default="all", choices=["all", "connected"])
    sub.add_parser("rules")
    a = p.parse_args(argv)

    if a.cmd == "count":
        keys = a.stats.split(",")
        fam = left_growth(a.rule, a.N, a.init)
        print("n " + " ".join(f"{k:>12s}" for k in keys))
        for n in sorted(fam):
            s = statistics.summarize(fam[n], keys)
            print(f"{n:<2d}" + " ".join(f"{s[k]:12d}" for k in keys), flush=True)
    elif a.cmd == "formula":
        for n, d in formulas.counts(a.rule, a.N).items():
            print(n, " ".join(f"{k}={v}" for k, v in d.items()))
    elif a.cmd == "list":
        for M in sorted(left_growth(a.rule, a.n, a.init)[a.n]):
            rel = " ".join(f"{x}<{y}" for x, y in cover_relations(M)) or "(antichain)"
            print(to_string(M), " ", rel)
    elif a.cmd == "rules":
        for r in RULES:
            desc = DESCRIPTION.get(r, "extremal rule")
            print(f"{r:9s} dual={DUAL[r]:9s} operad={'yes' if r in OPERADIC else 'no ':3s} {desc}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
