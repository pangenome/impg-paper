# one stretch of a region in every panel sequence: bases between two anchors, longest run of one base, scored syncmers that lie in it (all, on every candidate, masked), for the magnets and for the other sequences
# runs.py TEST REGION START END (GRCh38)
import sys, io, tarfile, glob, statistics as st, collections, re
import os
from concurrent.futures import ProcessPoolExecutor
import slib; from s2 import *; from goodmat import RD, seqs; from diffs0 import lift
t, r, A, B = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); c = r.split("_")[0]; g0 = int(r.split("_")[1]); PT = PANEL.get(t, t)
def one(a):
    n, s, ref = a; L = lift(ref, s); return n, L[A - g0], L[B - g0]
if __name__ == "__main__":
    with ProcessPoolExecutor(int(os.environ["J"])) as ex:
        z = cases(t, [r], ex)[r]; S = seqs(RD[PT], c, r); ref = next(v for k, v in S.items() if k.startswith("grch38#")); iv = {n: (a, b) for n, a, b in ex.map(one, [(n, s, ref) for n, s in S.items()])}
    R = z.R; T = tarfile.open(sorted(glob.glob(f"{slib.D}/pos/{PT}/{c}.*.tar.gz"))[0]); m = next(x for x in T if x.name.endswith(r + ".tsv")); PW = {(f[1], int(f[2])): (f[4], [(abs(int(y.split(":")[0])), int(y.split(":")[1])) for y in f[5].split(",")]) for f in (l.rstrip("\n").split("\t") for l in io.TextIOWrapper(T.extractfile(m)) if l[0] == "W")}
    mag = collections.Counter(i for v in z.P.values() if v["bad"] for i in v["cl"] if not any(z.g1(i, a) for a in v["tr"])); rows = []; none = 0
    for i, (cn, a, b, _) in enumerate(R.names):
        n = z.fa[z.c2f[i]]; _, fa, fb = split(n); s = S[n]; sd, P = PW[cn, a]; u, w = iv[n]; k = collections.Counter()
        for q, x in P:
            y = x - fa if sd == "+" else len(s) - (x - fa) - 63
            if y + 63 > u and y < w: k["all"] += 1; k["masked"] += q in R.X; k["scored"] += q in R.ix; k["norm"] += R.w[R.ix[q]] if q in R.ix else 0
        if not k["all"]: none += 1; continue   # a candidate that does not cover the stretch
        d = R.M[i]; rows.append((mag[i], n, w - u, max(len(m.group()) for m in re.finditer(r"(.)\1*", s[u:w])), k["all"], k["masked"], k["scored"], round(k["norm"], 1), round(float((R.w * d * d).sum()), 1)))
    print(t, r, f"stretch {A}-{B}, candidates", len(R.names), "without the stretch", none); print("sequence | wrong haplotypes on it | bases in the stretch | longest run | syncmers | masked | scored | their weight | weight of the whole sequence")
    for x in sorted(rows, key=lambda y: -y[0])[:6]: print("  magnet" if x[0] >= 3 else "  other ", x[1].split(":")[0], *x[:1], *x[2:], sep="\t")
    o = [x for x in rows if x[0] < 3]
    for j, nm_ in ((2, "bases"), (3, "longest run"), (4, "syncmers"), (5, "masked"), (6, "scored"), (7, "weight in the stretch"), (8, "weight of the whole sequence")):
        v = sorted(x[j] for x in o); print("  other sequences", len(o), nm_, "min", v[0], "q10", v[len(v) // 10], "median", st.median(v), "q90", v[-len(v) // 10], "max", v[-1], "| magnets", [x[j] for x in rows if x[0] >= 3], "| rank of the magnets from the lowest", [sum(y[j] < x[j] for y in rows) + 1 for x in rows if x[0] >= 3], "of", len(rows))
