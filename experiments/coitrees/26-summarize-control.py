# Summarize bench-impg/control.tsv: per step and build, median wall, CPU, RSS, and paired ratio against main
# (same round), with the count of rounds where the build was slower than main, and distinct output md5s.
# Usage: python3 26-summarize-control.py control.tsv
import csv, statistics as st, sys
from collections import defaultdict
r = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
d = defaultdict(dict)
for x in r:
    d[(x["step"], x["rep"])][x["build"]] = x
print("step\tbuild\treps\twall_s_median\twall_min-max\tcpu_s_median\tmaxrss_kib_median\tratio_vs_main_median\tratio_min-max\tslower_than_main\tmd5s")
for step in ("index", "q5"):
    for b in ("main", "main2", "fix", "hybridtip"):
        xs = [x for x in r if x["step"] == step and x["build"] == b]
        w = [float(x["wall_s"]) for x in xs]
        c = [float(x["user_s"]) + float(x["sys_s"]) for x in xs]
        m = [int(x["maxrss_kib"]) for x in xs]
        rat = sorted(float(v[b]["wall_s"]) / float(v["main"]["wall_s"]) for k, v in d.items() if k[0] == step and b in v and "main" in v)
        print(f"{step}\t{b}\t{len(xs)}\t{st.median(w):.2f}\t{min(w):.2f}-{max(w):.2f}\t{st.median(c):.2f}\t{st.median(m):.0f}\t{st.median(rat):.3f}\t{rat[0]:.3f}-{rat[-1]:.3f}\t{sum(1 for q in rat if q > 1)}/{len(rat)}\t{len(set(x['md5'] for x in xs))}:{','.join(sorted(set(x['md5'][:8] for x in xs)))}")
