# Summarize 07-impg-bench.sh results: per dataset and step, median wall / user+sys / peak RSS for each build,
# paired ratio (candidate / reference) per rep, and whether every output md5 matches the reference.
# Usage: python3 09-summarize-impg.py RESULTS.tsv REF_BUILD
import csv, statistics as st, sys
from collections import defaultdict
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
ref = sys.argv[2]
d = defaultdict(dict)
for r in rows:
    d[(r["dataset"], r["step"], int(r["rep"]))][r["build"]] = r
builds = sorted({r["build"] for r in rows}, key=lambda b: (b != ref, b))
steps = list(dict.fromkeys(r["step"] for r in rows))
print("dataset\tstep\tbuild\treps\twall_s_median\tcpu_s_median\tmaxrss_kib_median\tmaxrss_kib_min-max\tpaired_wall_ratio_median\tpaired_maxrss_ratio_median\tmd5_same_as_ref_all_reps\tmd5_sorted_same")
for ds in dict.fromkeys(r["dataset"] for r in rows):
    for s in steps:
        reps = sorted(k[2] for k in d if k[0] == ds and k[1] == s)
        for b in builds:
            rs = [d[(ds, s, k)][b] for k in reps if b in d[(ds, s, k)]]
            if not rs:
                continue
            wall = [float(x["wall_s"]) for x in rs]
            cpu = [float(x["user_s"]) + float(x["sys_s"]) for x in rs]
            rss = [int(x["maxrss_kib"]) for x in rs]
            pr_w, pr_m, same, sames = [], [], True, True
            for k in reps:
                p = d[(ds, s, k)]
                if b in p and ref in p:
                    a, c = p[ref], p[b]
                    if float(a["wall_s"]) > 0:
                        pr_w.append(float(c["wall_s"]) / float(a["wall_s"]))
                    pr_m.append(int(c["maxrss_kib"]) / int(a["maxrss_kib"]))
                    same &= a["md5"] == c["md5"]
                    sames &= a["md5_sorted"] == c["md5_sorted"]
            # the reference must also agree with itself across reps
            if b == ref:
                same = len({x["md5"] for x in rs}) == 1
                sames = len({x["md5_sorted"] for x in rs}) == 1
            f = lambda v: f"{st.median(v):.3f}" if v else "NA"
            print(f"{ds}\t{s}\t{b}\t{len(rs)}\t{st.median(wall):.2f}\t{st.median(cpu):.2f}\t{st.median(rss):.0f}\t{min(rss)}-{max(rss)}\t{f(pr_w)}\t{f(pr_m)}\t{same}\t{sames}")
