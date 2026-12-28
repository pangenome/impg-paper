# SYNG counterfactual on one region: the syncmers (and their pairs) of one or more stretches of GRCh38 get their expected reads, or are left out of the score, in all people. Control: a stretch of the same number of scored syncmers somewhere else in the region.
# cfs.py REGION START-END[,START-END...] TEST [TEST...]
import sys, io, tarfile, glob, statistics as st, collections, re
import os
from concurrent.futures import ProcessPoolExecutor
import slib; from s2 import *; from goodmat import RD, seqs; from diffs0 import lift
def one(a): n, s, ref = a; return n, lift(s, ref)
def syncmer_places(PT, r, z, ex):   # scored syncmer -> set of GRCh38 positions (start) over all candidates
    c = r.split("_")[0]; g0 = int(r.split("_")[1]); S = seqs(RD[PT], c, r); ref = next(v for k, v in S.items() if k.startswith("grch38#")); L = dict(ex.map(one, [(n, s, ref) for n, s in S.items()])); o = collections.defaultdict(set)
    T = tarfile.open(sorted(glob.glob(f"{slib.D}/pos/{PT}/{c}.*.tar.gz"))[0]); m = next(x for x in T if x.name.endswith(r + ".tsv"))
    for l in io.TextIOWrapper(T.extractfile(m)):
        if l[0] != "W": continue
        f = l.rstrip("\n").split("\t"); i = next((i for i, y in enumerate(z.R.names) if y[0] == f[1] and y[1] == int(f[2])), None)
        if i is None or z.c2f[i] < 0: continue
        n = z.fa[z.c2f[i]]; _, fa, fb = split(n); s = S[n]
        for y in f[5].split(","):
            k, x = y.split(":"); u = int(x) - fa; u = u if f[4] == "+" else len(s) - u - 63
            if 0 <= u and u + 63 <= len(s): o[abs(int(k))].add((g0 + L[n][u], g0 + L[n][min(u + 62, len(s))]))
    return o
def cf(z, sel):   # sel: features changed -> table of the calls of all people
    w = z.R.w * ~sel; W1 = z.R.setw(w); o = {}
    for q, v in z.P.items():
        e = z.expected(v)[0]; o[q] = (v["bad"], bool(z.right(v["x"], v)[0]), bool(z.right(np.where(sel, e, v["x"]), v)[0]), bool(z.right(v["x"], v, W1)[0]))
    return o
def show(o, name):
    b = [x for x in o.values() if x[0]]; g = [x for x in o.values() if not x[0]]
    print(f"   {name}: expected reads: wrong that become right {sum(x[2] for x in b)} of {len(b)}, right that become wrong {sum(not x[2] for x in g)} of {len(g)} | left out: wrong that become right {sum(x[3] for x in b)} of {len(b)}, right that become wrong {sum(not x[3] for x in g)} of {len(g)} | rebuilt as they are: wrong that become right {sum(x[1] for x in b)}, right that become wrong {sum(not x[1] for x in g)}")
def pick(z, pl, iv):   # features of the stretches: syncmers that touch one, pairs with one of them
    s = {k for k, v in pl.items() if any(a <= y and x <= b for x, y in v for a, b in iv)}; return np.array([(k in s) if isinstance(k, int) else abs(k[0]) in s or abs(k[1]) in s for k in z.R.keys])
if __name__ == "__main__":
    r = sys.argv[1]; iv = [tuple(map(int, x.split("-"))) for x in sys.argv[2].split(",")]
    with ProcessPoolExecutor(int(os.environ["J"])) as ex:
        for t in sys.argv[3:]:
            z = cases(t, [r], ex)[r]; pl = syncmer_places(PANEL.get(t, t), r, z, ex); sel = pick(z, pl, iv); nb = sum(v["bad"] for v in z.P.values()); print("==", t, r, "people", len(z.P), "wrong", nb, "| features of the stretches", int(sel.sum()), "of", len(sel), "scored, syncmers", int((sel & z.R.isn).sum()))
            sig = [(z.R.w * v["x"] ** 2)[sel].sum() / (z.R.w * v["x"] ** 2).sum() for v in z.P.values()]; ra = {b: [] for b in (True, False)}; ot = {b: [] for b in (True, False)}
            for v in z.P.values():
                e, T2, dn, de = z.expected(v); m = sel & z.R.isn & (T2 > 0) & (z.R.w > 0); n = ~sel & z.R.isn & (T2 > 0) & (z.R.w > 0)
                if e[m].sum(): ra[v["bad"]].append(v["x"][m].sum() / e[m].sum()); ot[v["bad"]].append(v["x"][n].sum() / e[n].sum())
            f = lambda q: f"{st.median(q):.2f} (n {len(q)})" if q else "none"; print("   reads over expected on the syncmers of the true pair, median of the people: in the stretches, wrong", f(ra[True]), "right", f(ra[False]), "| in the rest of the region, wrong", f(ot[True]), "right", f(ot[False]))
            show(cf(z, sel), "stretches"); a0, b0 = int(r.split("_")[1]), int(r.split("_")[2]); L = sum(b - a for a, b in iv); best_ = []
            rest = [x for x in range(a0, b0 - L, 100) if all(x + L < a - 63 or x > b + 63 for a, b in iv)]; k = [(int(pick(z, pl, [(x, x + L)]).sum()), x) for x in rest[::max(1, len(rest) // 40)]]; tgt = int(sel.sum()); k.sort(key=lambda y: abs(y[0] - tgt))
            for n, x in k[:3]: show(cf(z, pick(z, pl, [(x, x + L)])), f"control stretch {x}-{x + L} ({n} features)")
