# Data

`counts/` contains the raw logs of the labelled enumerations used in the paper
([doi:10.31219/osf.io/vg7pr_v2](https://doi.org/10.31219/osf.io/vg7pr_v2)); the logs for Section 4 are in `../iso`.

* `A_<rule>.txt`: Method A (`build/pmgen <rule> agg N`), initial set `{I2, C2}`
* `A_boundary_conn.txt`: Method A with initial set `{C2}`
* `B_<rule>15.txt`: Method B (`build/pmrs <rule> 15`), orders `n <= 15`
* `counts.csv`: all logs in one table (`scripts/make_csv.py`)
* `performance.txt`: wall-clock time and peak resident memory of `pmgen` and `pmrs`

Line format: `n=<order> total=<|G_n|> connected=<#connected> selfdual=<#M with M = M^F>
selfdual_conn=<#connected and F-symmetric> [time=<seconds for this level>]`.
For `n = 2` only the total is printed.

`legacy/` (under `../legacy/data`) holds the growth logs of version 1 of the software.


## Classification statistics

`classification_n10.json`: for every model (`general` General Composition, `minimal` Minimal Variant, `maximal` Maximal Variant, `boundary` Boundary-Restricted, `total`=(a) Total Propagation, `isolated`=(b) Isolated Variant, `pred_dominant`=(c) Predecessor Dominant, `succ_dominant`=(d) Successor Dominant, `fully_isolated`=(e) Fully Isolated, `f` Successor Dominant Detached, `g` Predecessor Dominant Detached; see the table in the top-level README) and both initialisations (`both` = (2.8), `chain` = (2.12)), the numbers of generated matrices of order n = 3..10 that are valid, connected, self-dual, semi-left / semi-right / double / semi-equi-dualizable, and accepted by Procedures 21 and 22. Produced by `legacy/run_legacy_classification.py` (the first-release `PosetOperad`/`PosetProcessor` code); `make classification` recomputes the same table with `src/posetmatrices/procedures.py`; the result is
`classification.json` (keys `rule/aggregated`, `rule/connected_init`). The two files agree on all 1760 statistics
except the direct-sum counts (Procedure 22) at orders 9 and 10: the legacy `get_principal_submatrix` takes the
component indices from a Python `set`, whose iteration order is not increasing once labels reach 8, so it extracts
permuted, non-triangular submatrices. `classification.json` sorts the indices (Procedure 22, Step 1) and is the
correct one; e.g. for composition (e) at order 9 it gives 55 = F_10 (every member is a disjoint union of [1]'s
and C_2's), the legacy file 34. Direct-sum counts are not used in the paper.
