"""Collect all enumeration logs into one CSV: rule,init,method,n,total,connected,selfdual,selfdual_conn."""
import csv, os, re, sys

d = sys.argv[1] if len(sys.argv) > 1 else "data/counts"
w = csv.writer(sys.stdout)
w.writerow(["rule", "init", "method", "n", "total", "connected", "selfdual", "selfdual_conn"])
for fname in sorted(os.listdir(d)):
    m = re.match(r"([AB])_([a-z]+?)(_conn)?(15)?\.txt$", fname)
    if not m:
        continue
    method = "A:bfs-hash" if m.group(1) == "A" else "B:reverse-search"
    init = "conn" if m.group(3) else "agg"
    for line in open(os.path.join(d, fname)):
        mm = re.match(r"n=(\d+)\s+(.*)", line)
        if not mm:
            continue
        kv = dict(re.findall(r"(\w+)=(\d+)", mm.group(2)))
        w.writerow([m.group(2), init, method, mm.group(1)] +
                   [kv.get(k, "") for k in ("total", "connected", "selfdual", "selfdual_conn")])
