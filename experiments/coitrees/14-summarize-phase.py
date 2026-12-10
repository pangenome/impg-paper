# Median seconds per phase and the RSS / high-water mark at the end of each phase, from 12-phase-profile.sh.
# Usage: python3 14-summarize-phase.py PHASE.tsv...
import csv, statistics as st, sys
from collections import defaultdict
for f in sys.argv[1:]:
    d, order = defaultdict(list), []
    for r in csv.DictReader(open(f), delimiter="\t"):
        k = (r["name"], r["meta"], int(r["n"]), r["phase"])
        d[k].append((float(r["seconds"]), int(r["vmrss_kib"]), int(r["vmhwm_kib"])))
        if k not in order:
            order.append(k)
    print("name\tmeta\tn\tphase\treps\tseconds_median\tseconds_min-max\trss_end_MiB\thwm_end_MiB")
    for k in order:
        v = d[k]
        s = [x[0] for x in v]
        print(f"{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{len(v)}\t{st.median(s):.4f}\t{min(s):.4f}-{max(s):.4f}\t{st.median([x[1] for x in v])/1024:.0f}\t{st.median([x[2] for x in v])/1024:.0f}")
