# Summarize 08-coitrees-bench.sh: per (tree, meta, n), medians for base and candidate, paired ratios
# (candidate / base, same rep and seed), and whether the query checksums agree in every rep.
# Usage: python3 11-summarize-coitrees.py BENCH.tsv
import csv, statistics as st, sys
from collections import defaultdict
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
g = defaultdict(dict)
for r in rows:
    g[(r["tree"], r["meta"], int(r["n"]), int(r["rep"]))][r["impl"]] = r
keys = sorted({k[:3] for k in g}, key=lambda k: (k[0], k[1], k[2]))
med = lambda v: st.median(v)
print("tree\tmeta\tn\treps\tbuild_s_base\tbuild_s_new\tbuild_ratio_paired_median\tbuild_ratio_min-max\tpeak_added_MiB_base\tpeak_added_MiB_new\tpeak_ratio_paired_median\tprocess_maxrss_MiB_base\tprocess_maxrss_MiB_new\tquery_s_base\tquery_s_new\tquery_ratio_paired_median\tchecksums_equal")
for k in keys:
    reps = sorted(x[3] for x in g if x[:3] == k and {"base", "new"} <= set(g[x]))
    P = [g[k + (r,)] for r in reps]
    v = lambda imp, col: [float(p[imp][col]) for p in P]
    br = [float(p["new"]["build_s"]) / float(p["base"]["build_s"]) for p in P]
    pr = [float(p["new"]["build_peak_added_kib"]) / float(p["base"]["build_peak_added_kib"]) for p in P]
    qr = [float(p["new"]["query_s"]) / float(p["base"]["query_s"]) for p in P]
    eq = all(p["new"]["checksum"] == p["base"]["checksum"] for p in P)
    print(f"{k[0]}\t{k[1]}\t{k[2]}\t{len(P)}\t{med(v('base','build_s')):.4f}\t{med(v('new','build_s')):.4f}\t{med(br):.3f}\t{min(br):.3f}-{max(br):.3f}\t"
          f"{med(v('base','build_peak_added_kib'))/1024:.1f}\t{med(v('new','build_peak_added_kib'))/1024:.1f}\t{med(pr):.3f}\t"
          f"{med(v('base','process_maxrss_kib'))/1024:.1f}\t{med(v('new','process_maxrss_kib'))/1024:.1f}\t"
          f"{med(v('base','query_s')):.4f}\t{med(v('new','query_s')):.4f}\t{med(qr):.3f}\t{eq}")
