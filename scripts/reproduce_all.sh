#!/usr/bin/env bash
# Recompute every enumerated count of the paper into data/counts/ (idempotent).
# Times on a 2-core laptop: Method A ~15 min, Method B ~40 min (n <= 15).
set -euo pipefail
cd "$(dirname "$0")/.."
make all
OUT=data/counts
mkdir -p "$OUT"
echo "[Method A] breadth-first generation with hashing (Procedure 1)"
for r in a b c d e f g; do build/pmgen "$r" agg 16 > "$OUT/A_$r.txt"; done
build/pmgen boundary agg  14 > "$OUT/A_boundary.txt"
build/pmgen boundary conn 14 > "$OUT/A_boundary_conn.txt"
for r in general min max; do build/pmgen "$r" agg 13 > "$OUT/A_$r.txt"; done
echo "[Method B] reverse search without deduplication (supplementary, not in the paper)"
for r in general min; do build/pmrs "$r" 15 > "$OUT/B_${r}15.txt"; done
echo "[Method C] closed forms vs. data"
python3 scripts/check_formulas.py "$OUT"
python3 scripts/make_csv.py "$OUT" > "$OUT/counts.csv"
echo "done: see $OUT/counts.csv"
