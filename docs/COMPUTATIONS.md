# How each number was computed

Theorem, table and section numbers refer to the paper, [doi:10.31219/osf.io/vg7pr_v2](https://doi.org/10.31219/osf.io/vg7pr_v2).

All logs are in `data/counts/`. File names: `A_<rule>.txt` (Method A, `pmgen`, initial set
`{I₂, C₂}`), `A_boundary_conn.txt` (initial set `{C₂}`), `B_<rule>15.txt` (Method B, `pmrs`).
Each line reads `n=.. total=.. connected=.. selfdual=.. selfdual_conn=..` (and the time per level
for Method A).

| quantity | range | methods | proof |
|---|---|---|---|
| `G_n(□)`, `G_n(▽)`, `G_n(△)`: total, connected, F-symmetric | `n ≤ 13` (A), `n ≤ 15` (B), `n ≤ 9` (Python) | A, B, Python, formulas | Theorems 2.8, 2.14, 3.2, Corollary 2.16 |
| F-symmetric members of `G_n(▽)` | `n ≤ 15` | A, B, Python | computational observation |
| `G(▽) ∩ G(△)` | `n ≤ 9` (as sets) | Python | computational observation |
| `G_n(◇)` total, connected | `n ≤ 14` | A, Python (`n ≤ 9`), formulas | Theorem 2.26 |
| `G_n(◇)` F-symmetric | `n ≤ 14` | A, formulas | Proposition 3.3 (odd), Theorem 3.4 (even) |
| rules (a), (e) | `n ≤ 16` | A, Python (`n ≤ 13`), formulas | Theorem 2.28 |
| rules (b), (c), (d), (f), (g) | `n ≤ 16` | A, Python (`n ≤ 13`) | Theorem 2.31 (structure), Theorem 2.32 ((c), (d)) |
| cut-pair factorisation (2.44) | `n ≤ 11` | Python (`scripts/` and tests) | proved for (c), (d) (Theorem 2.32); observed for (f), (g) |
| right growth, two-sided closure (Table 2) | `n ≤ 9` / `n ≤ 8` | Python | Theorems 2.3, 2.10 (□) |
| semi-left/right, double dualizable (□) | `n ≤ 10` | Python, original classifier (`n ≤ 8`) | Theorem 3.19 |
| isomorphism classes (Section 4, Tables 5–24) | `n ≤ 16` (`n ≤ 18` for Tables 23–24) | nauty (`iso/`), independent Python checks | Theorems 4.5–4.20 |
| the two missing posets of order 5 | `n = 5` | Python (all 63 posets generated from scratch) | supplementary computation, not in the paper |

## Timings (2-core virtual machine, 7 GB RAM, no GPU)

From `data/counts/performance.txt` (wall clock, all levels `n ≤ N`):

```
A general n<=11  0.75 s     65 MB        B general n<=11  0.96 s   1.5 MB
A general n<=12  5.2 s     458 MB        B general n<=12  5.3 s    1.5 MB
A general n<=13  31.0 s   1.54 GB        B general n<=13  30.7 s   1.5 MB
A general n<=14  (would need ~9 GB)      B general n<=14  178 s    1.5 MB
                                         B general n<=15  1096 s   1.5 MB
                                         B min     n<=15  1076 s   1.5 MB
```

Both generators process about 10⁶ matrices per second and core. Method B uses constant memory and is
trivially parallel: subtrees of the search tree below a fixed depth are independent.

## Validation performed for the paper

1. `pmgen` vs. the Python reference: all rules, `n ≤ 9` (unit tests) and `n ≤ 13` for rules (a)–(g).
2. `pmrs` vs. `pmgen`: operadic rules, `n ≤ 13`, all four statistics agree.
3. `scripts/check_formulas.py`: every proved closed form against all logs (exit status 0).
4. Decoders: every member of `G_n(□)` and `G_n(▽)` for `n ≤ 8` is decoded to its tree and re-encoded.
5. Property (H) for □, ▽, △ checked on all members of order `≤ 8`, together with the failure for ◇.
6. The original classifier code (`legacy/src/poset_processor.py`) on the new families agrees with
   `posetmatrices.statistics`.

## Guessing

`scripts/guess_relations.py` searches for polynomial equations `P(x, f) = 0` and linear recurrences
with polynomial coefficients by exact nullspace computations, keeping some terms for checking. It was
used only to *suggest* formulas, for example the recurrence in Remark 7.9. Every formula stated as a
theorem in the paper is proved there and checked against terms that were not used in the fit.
