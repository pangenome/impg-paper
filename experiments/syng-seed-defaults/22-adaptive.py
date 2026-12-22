"""Adaptive search from two finished runs: per region and haplotype take the rows of FIRST, and those of SECOND when FIRST has no query row (rule none, what impg does), when its
query rows cover less than half of the region length (rule half), or when no FIRST result spans the region (rule span). One decision per region and haplotype, used for both files:
the prototype decides once, on its chains. Check: for 4 then 3 with rule none q.bed and r0.sup equal the direct run (syng.adaptrun, adaptrun).
Usage: python3 -I 22-adaptive.py RUNS FIRST SECOND none|half|span LABEL REGIONS_BED...   (writes RUNS/LABEL/{q.bed,r0.sup} and LABEL.done, retry counts on stdout)"""
import sys, os, shutil, collections
R, first, second, rule, lab = sys.argv[1:6]; D = collections.defaultdict
L = {}
for p in sys.argv[6:]:
    for l in open(p): f = l.rstrip("\n").split("\t"); L[f[3]] = int(f[2]) - int(f[1])
hap = lambda c: "#".join(c.split("#")[:2])
def load(run, name):
    d = D(list)
    for l in open(f"{R}/{run}/{name}"):
        f = l.split("\t"); d[f[3].rstrip("\n"), hap(f[0])].append(l)
    return d
def bp(rows):
    d, t = D(list), 0
    for l in rows: f = l.split("\t"); d[f[0]].append((int(f[1]), int(f[2])))
    for v in d.values():
        e = 0
        for a, b in sorted(v): t += max(0, b - max(a, e)); e = max(e, b)
    return t
out = f"{R}/{lab}"; os.makedirs(out, exist_ok=True); n = collections.Counter()
Q, G = load(first, "q.bed"), load(second, "q.bed"); spans = set(load(first, "r0.sup"))
take = {k for k in set(Q) | set(G) if k not in Q or rule == "half" and 2 * bp(Q[k]) < L[k[0]] or rule == "span" and k not in spans}
for name in ("q.bed", "r0.sup"):
    A, B = load(first, name), load(second, name); assert {k[0] for k in A} | {k[0] for k in B} <= set(L)
    with open(f"{out}/{name}", "w") as o:
        for k in sorted(set(A) | set(B)): o.writelines(B[k] if k in take and k in G else A[k])
gain = {k for k in take if k in G}
n.update(pairs_first=len(Q), pairs_second=len(G), pairs_from_second=len(gain), regions=len(L), regions_that_gain=len({k[0] for k in gain}))
t = f"{R}/{second}/"   # the times are not measured here: those of SECOND keep the tables complete
for x in ("query.time", "refine0.time", "time.tsv"):
    if os.path.exists(t + x): shutil.copy(t + x, out)
open(f"{out}.done", "w").write("0\n"); print(lab, dict(n))
