# From phase/round.tsv: per variant and metadata, median over reps of (a) total construction time (all phases
# from sort on, collect excluded since it is the same code), (b) reorder time (every phase after recursion),
# (c) peak VmHWM during construction minus VmRSS after collect.
# Usage: python3 19-summarize-round.py round.tsv
import csv, statistics as st, sys
from collections import defaultdict
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
runs = defaultdict(list)
for r in rows:
    runs[(r["name"], r["meta"], r["n"], r["rep"])].append(r)
agg = defaultdict(lambda: defaultdict(list))
names = list(dict.fromkeys(r["name"] for r in rows))
early = {"collect", "clone", "sort", "traverse", "idx_setup", "recursion"}
for (v, m, n, rep), ph in runs.items():
    tot = sum(float(p["seconds"]) for p in ph if p["phase"] != "collect")
    reo = sum(float(p["seconds"]) for p in ph if p["phase"] not in early) + sum(float(p["seconds"]) for p in ph if p["phase"] == "clone")
    rss_c = int(next(p for p in ph if p["phase"] == "collect")["vmrss_kib"])
    peak = max(int(p["vmhwm_kib"]) for p in ph) - rss_c
    for k, x in (("tot", tot), ("reo", reo), ("peak", peak)):
        agg[(v, m, n)][k].append(x)
print("variant\tmeta\tn\treps\tbuild_s_median(sort..end)\tbuild_s_min-max\treorder_s_median(clone+after recursion)\tpeak_added_MiB_median")
for m in dict.fromkeys(r["meta"] for r in rows):
    for n in dict.fromkeys(r["n"] for r in rows):
        for v in names:
            a = agg.get((v, m, n))
            if not a:
                continue
            print(f"{v}\t{m}\t{n}\t{len(a['tot'])}\t{st.median(a['tot']):.3f}\t{min(a['tot']):.3f}-{max(a['tot']):.3f}\t{st.median(a['reo']):.3f}\t{st.median(a['peak'])/1024:.0f}")
