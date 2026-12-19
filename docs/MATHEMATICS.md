# Mathematical documentation

Map from the results of the paper to the code.
Labels are 1-based in the paper and 0-based in the code. Convention: `M[i][j] = 1` iff `j ⪯ i`
(row `i` = elements below `i`, column `j` = elements above `j`).

| paper | content | code |
|---|---|---|
| Def. 1.1–1.4 | poset matrix, Max/Min (column/row sums equal to 1), dual `M^op`, `+`, `⊕` | `procedures.py`: Procedures 3, 12; `matrices.py` |
| §1.2, Def. 1.5 | large Schröder `S_n`, super-Catalan `s_n`, Fibonacci `F_n` (recurrence, gf, Binet, palindromic compositions (1.6)), (alternating) Schröder trees | `formulas.py`, `structure.py`, `tests/test_derived_sequences.py` |
| §1.3, Def. 1.6, Lemma 1.7, Table 1 | derived profiles: interleaving, duplication, lacunary form, complementary difference, partial sums; Fibonacci profiles (2.43) of models (b), (f), (g) | `tests/test_derived_sequences.py` |
| Def. 2.1, Procedure 1, Prop. 2.2 | generated families `G_n`, `Gᶜ_n`; EnumerateOperadicPosets | `procedures.enumerate_operadic_posets`, `generate.left_growth`, `csrc/pmgen.c` |
| Thm. 2.3, Thm. 2.9, Table 2 | direction of growth: left growth = suboperad / two-sided closure; right growth (caterpillars) | `generate.left_growth`, `right_growth`, `closure` |
| Table 2, eq. (2.6) | the eleven compositions `[[A11,0,0],[U,B,0],[A21,V,A22]]` | `procedures.py` Procedures 2, 5–10; `rules.py` |
| Thm. 2.7, Cor. 2.8 | `G_n(□)` = interval series–parallel matrices; `Φ` bijection; `S_{n-1}`, `s_n` | `structure.phi`, `decode_isp` |
| Thm. 2.13, Cor. 2.15 | minimal/maximal families; `Ψ`, rewriting system | `structure.py` |
| Lemmas 2.17–2.23, Thm. 2.24 | boundary composition, `⊠`-decomposition, GF `4x/(3−5x+√(1−6x+x²))` | `structure.py`, `formulas.boundary_counts` |
| Thm. 2.26 | (a), (e): Fibonacci `F_{n+1}`; self-dual `F_{m+2}` / `F_{m+1}` | `formulas.fibonacci_counts` |
| Procedure 10, Table 3, Prop. 2.28, Thm. 2.29, Problem 2.30 | block compositions (b), (c), (d), (f), (g) | `procedures.generate_block_compositions` |
| Procedures 11–15 | validation, dual, self-duality, triviality, connectivity | `procedures.py` |
| Thm. 3.3, Prop. 3.4, Conj. 3.5 | self-dual counts (50)–(68) | `scripts/check_formulas.py` |
| Procedures 16–19, Thm. 3.19, Prop. 3.20 | semi-left / semi-right / double / semi-equidualizable | `procedures.py` |
| Lemma 3.22, Procedures 20–21, Thm. 3.23, Def. 3.24, Cor. 3.25 | structure of DD_n, SL_{n,2}, SR_{n,2} in all of PM(n); transformations double ↔ semi-dualizable; involutions F_L, F_R | `procedures.py`, `tests/test_involution.py` |
| Procedure 22, Lemma 3.28, Prop. 3.29 | `IsOrdinalSumDecomposable` (counts (75)–(79) are acceptances of this procedure) | `procedures.is_ordinal_sum_decomposable`; exact test `statistics.is_ordinal_sum` |
| Procedure 23 | principal submatrix, direct-sum decomposition | `procedures.py` |
| §4.2, Table 5 | reverse-search variant (canonical parent, no hash set), n = 14, 15 for □, ▽, △ | `csrc/pmrs.c`, `data/counts/RS_*.txt` |
