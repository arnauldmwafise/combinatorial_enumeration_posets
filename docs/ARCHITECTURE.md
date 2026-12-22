# Architecture

```
csrc/pmgen.c          Procedure 1, compiled   all 11 rules, 128-bit keys, open-addressing hash set
csrc/pmrs.c           reverse-search variant, supplementary   reverse search for general/min/max, recursion depth <= 24
src/posetmatrices/
    matrices.py       representation, sums, flip, components, extremal elements, keys
    rules.py          compose(A, B, i, rule) for the 11 rules; DUAL; OPERADIC
    generate.py       left_growth, right_growth, closure, contraction, reverse_search
    structure.py      alternating trees, phi/psi, decode_isp/decode_min, up_flagged (class A), box, Fibonacci
    statistics.py     connected, F-symmetric, semi-left/right, double dualizable, ordinal sums
    formulas.py       Schroeder/Fibonacci numbers and all generating functions (exact integers)
    __main__.py       command line: count | formula | list | rules
scripts/
    reproduce_all.sh  rebuild every log in data/counts
    check_formulas.py compare closed forms with the logs (sympy), print documented discrepancies
    make_csv.py       logs -> data/counts/counts.csv
    guess_relations.py exact guessing of algebraic / D-finite relations
tests/                pytest suite (70 tests, ~20 s)
```

## Data flow

```
          +-----------+    A_*.txt     +---------------------+
pmgen --->|           |--------------->|                     |
pmrs  --->| data/     |    B_*.txt     | check_formulas.py   |---> pass/fail + discrepancies
          | counts/   |--------------->|  (closed forms)     |
          +-----------+                +---------------------+
                |                                ^
                v                                |
           make_csv.py -> counts.csv      formulas.py / sympy
```

## Representation

A matrix of order `n` is a sequence of `n` row masks; row `j` is the down-set of `j`, so it has bit
`j` set and no bit above `j`. In C, rows are `uint16_t` (pmgen) or `uint32_t` (pmrs). A key packs the
strictly lower parts of rows `2..n` into `n(n−1)/2 ≤ 120` bits, plus a sentinel bit, so that `0` can
mark empty hash slots.

Composition (`compose` in both languages) builds every row with `O(1)` word operations
(one word operation per row). For `a > i` the new row is `X_a | V_a | ((ρ_a >> i) << (i + m − 1))`.

## Reverse search (pmrs)

`visit(A)` records statistics and, if `n < NMAX`, forms the `2n` children `A ∘ᵢ β`. A child `M` is
accepted iff no decomposition pair `(j, β') > (i, β)` exists, scanning `j` downwards with `C₂ > I₂`.
A pair is tested by contraction, recomposition and comparison, each `O(n)`. Correctness is
documented in this file; it is a supplementary tool not used for the tables of the paper.

## Adding a rule

1. Add its `U, V, X` choice to `_U_ROW`, `_V_COL`, `_X_BLK` in `rules.py` and to the `switch`
   statements of `compose` in `pmgen.c`.
2. Add its dual to `DUAL` and run `pytest tests/test_rules.py` (the duality test will fail if it is wrong).
3. Add a line to `scripts/reproduce_all.sh`.
