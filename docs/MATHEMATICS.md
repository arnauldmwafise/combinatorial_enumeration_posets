# Mathematical documentation

Map from the results of the paper ([doi:10.31219/osf.io/vg7pr_v2](https://doi.org/10.31219/osf.io/vg7pr_v2)) to the code.
Labels are 1-based in the paper and 0-based in the code. Convention: `M[i][j] = 1` iff `j ⪯ i`
(row `i` = elements below `i`, column `j` = elements above `j`).

| paper | content | code |
|---|---|---|
| Def. 1.1–1.4 | poset matrix, Max/Min (column/row sums equal to 1), dual `M^op`, `+`, `⊕` | `procedures.py`: Procedures 3, 11; `matrices.py` |
| §1.2, Def. 1.5 | large Schröder `S_n`, super-Catalan `s_n`, Fibonacci `F_n` (recurrence, gf, Binet, palindromic compositions (1.6)), (alternating) Schröder trees | `formulas.py`, `structure.py`, `tests/test_derived_sequences.py` |
| §1.3, Def. 1.6, Lemma 1.7, Table 1 | derived profiles: interleaving, duplication, lacunary form, complementary difference, partial sums; Fibonacci profiles (2.43) of models (b), (f), (g) | `tests/test_derived_sequences.py` |
| Def. 2.1, Procedure 1, Prop. 2.2 | generated families `G_n`, `Gᶜ_n`; EnumerateOperadicPosets | `procedures.enumerate_operadic_posets`, `generate.left_growth`, `csrc/pmgen.c` |
| Thm. 2.3, Thm. 2.10, Table 2 | direction of growth: left growth = suboperad / two-sided closure; right growth (caterpillars) | `generate.left_growth`, `right_growth`, `closure` |
| Table 3, eq. (2.6) | the eleven compositions `[[A11,0,0],[U,B,0],[A21,V,A22]]` | `procedures.py` Procedures 2, 5–10; `rules.py` |
| Thm. 2.8, Cor. 2.9 | `G_n(□)` = interval series–parallel matrices; `Φ` bijection; `S_{n-1}`, `s_n` | `structure.phi`, `decode_isp` |
| Thm. 2.14, Cor. 2.16 | minimal/maximal families; `Ψ`, rewriting system | `structure.py` |
| Lemmas 2.18–2.24, Prop. 2.23, 2.25, Thm. 2.26 | boundary composition, `⊠`-decomposition, GF `4x/(3−5x+√(1−6x+x²))` | `structure.py`, `formulas.boundary_counts` |
| Thm. 2.28 | (a), (e): Fibonacci `F_{n+1}`; self-dual `F_{m+2}` / `F_{m+1}` | `formulas.fibonacci_counts` |
| Procedure 10, Table 4, Prop. 2.29, 2.30, Thm. 2.31, 2.32 | block compositions (b), (c), (d), (f), (g); cut-pair factorisation and `P(x) = Cat(x − x⁴)` for (c), (d) | `procedures.generate_block_compositions` |
| Procedures 11–14 | dual, self-duality, triviality, connectivity | `procedures.py` |
| Thm. 3.2, Prop. 3.3, Thm. 3.4 | self-dual counts (3.1)–(3.16) | `scripts/check_formulas.py` |
| Procedures 15–18, Thm. 3.19, Prop. 3.20 | semi-left / semi-right / double / semi-equidualizable | `procedures.py` |
| Lemma 3.22, Procedures 19–20, Thm. 3.23, Def. 3.24, Cor. 3.25 | structure of DD_n, SL_{n,2}, SR_{n,2} in all of PM(n); transformations double ↔ semi-dualizable; involutions F_L, F_R | `procedures.py`, `tests/test_involution.py` |
| Procedure 21, Lemma 3.27, Prop. 3.28 | `IsOrdinalSumDecomposable` (counts (3.23)–(3.27) are acceptances of this procedure) | `procedures.is_ordinal_sum_decomposable`; exact test `statistics.is_ordinal_sum` |
| Procedure 22, Prop. 3.30 | principal submatrix, direct-sum decomposition | `procedures.py` |
| §4, Procedure 23, Tables 5–24, Thms. 4.5–4.20 | isomorphism classes (nauty certificates), semi-equidualizable and partial classes, partial double dualizable matrices of every depth | `iso/`, `depth_code/proof_check` |
| not in the paper | reverse-search variant (canonical parent, no hash set), n = 14, 15 for □, ▽, △ | `csrc/pmrs.c`, `data/counts/RS_*.txt` |
