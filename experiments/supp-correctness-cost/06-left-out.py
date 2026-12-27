"""The intervals that 06-human-ends.py does not compare: contigs where impg approximate and impg exact give another number of intervals.
Writes the gap that one mode merged and the other did not, and the largest shift of the ends in bp when we merge it in both.
Usage: python3 -I 06-left-out.py DIR OUT_TSV   (DIR has {approx,exact}/*.bed of one region length)"""
import glob, os, sys
from collections import defaultdict
D, out = sys.argv[1:]
def bed(p):
    d = defaultdict(list)
    for f in (l.rstrip("\n").split("\t") for l in open(p)): d[f[0], f[5]].append((int(f[1]), int(f[2])))
    return {k: sorted(v) for k, v in d.items()}
with open(out, "w") as o:
    o.write("region\tcontig\tstrand\texact_intervals\tapprox_intervals\tgap_bp\tlargest_shift_after_merging_bp\n")
    for p in sorted(glob.glob(f"{D}/exact/*.bed")):
        E, A = bed(p), bed(p.replace("/exact/", "/approx/"))
        for k in sorted(E.keys() | A.keys()):
            e, a = E.get(k, []), A.get(k, [])
            if len(e) == len(a): continue
            m, l = sorted((e, a), key=len, reverse=True)
            i, = [i for i in range(len(m) - 1) if any(s <= m[i][1] and m[i + 1][0] <= t for s, t in l)]   # stops unless exactly one gap
            j = m[:i] + [(m[i][0], m[i + 1][1])] + m[i + 2:]; assert len(j) == len(l), (p, k)
            o.write("\t".join(map(str, (os.path.basename(p)[:-4], *k, len(e), len(a), m[i + 1][0] - m[i][1], max(abs(x - y) for u, v in zip(j, l) for x, y in zip(u, v))))) + "\n")
print("done", file=sys.stderr)
