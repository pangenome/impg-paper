# SYNG, regions with a magnet: (1) which 63 bases have the decisive syncmers without reads (longest run of one base, tandem repeat, GC) against the other scored syncmers of the same true pairs, (2) how much of its weight every candidate has on syncmers that are short of reads in the people of the region (under half of the expected reads, all carriers together), and the rank of the magnet among the candidates
# comp.py JOBS -> comp.syn.tsv (counts per test, class of the syncmer), comp.rank.tsv (one row per magnet)
import sys, os, collections, io, tarfile, glob, time, statistics as st, numpy as np
from concurrent.futures import ProcessPoolExecutor
import slib; from magsyng import *; from goodmat import RD, seqs
def per(s, m=32):   # share of the bases equal to the base p before them, best p in 2 to 32
    a = np.frombuffer(s.encode(), np.uint8); return max(float((a[p:] == a[:-p]).mean()) for p in range(2, m + 1))
def run(s):
    b = n = 1
    for x, y in zip(s, s[1:]): n = n + 1 if x == y else 1; b = max(b, n)
    return b
def cls(s): r, g = run(s), sum(c in "GC" for c in s) / len(s); return "run of one base of 10 or more" if r >= 10 else "tandem repeat (90% equal at a distance of 2 to 32 bases)" if per(s) >= .9 else "GC 65% or more" if g >= .65 else "GC 30% or less" if g <= .3 else "none of these"
def job2(a):
    t, c, regs = a; W = walks(t, c, set(regs)); rows, best = allrows(); Q = sorted({q for q, r in rows[t]["SYNG"] if r in set(regs)}); D = {q: counts(t, c, q, set(regs)) for q in Q}; PT = PANEL.get(t, t); N = collections.Counter(); G = []
    P0 = {}
    with tarfile.open(sorted(glob.glob(f"{slib.D}/pos/{PT}/{c}.*.tar.gz"))[0]) as T:
        for m in T:
            r = next((r for r in regs if m.name.endswith(r + ".tsv")), None)
            if r: P0[r] = [l.rstrip("\n").split("\t") for l in io.TextIOWrapper(T.extractfile(m)) if l[0] == "W"]
    for r in regs:
        z = Case(t, r, W[r], {q: D[q][r] for q in Q if r in D[q]}); R = z.R; w = R.w; S = seqs(RD[PT], c, r); K = {}; ps = {}
        for f in P0[r]:   # 63 bases of every scored syncmer, from the first candidate that has it
            i = next((i for i, y in enumerate(R.names) if y[0] == f[1] and y[1] == int(f[2])), None)
            if i is None or z.c2f[i] < 0: continue
            n = z.fa[z.c2f[i]]; _, fa, fb = split(n); s = S[n]
            for y in f[5].split(","):
                k, x = y.split(":"); k = R.ix.get(abs(int(k))); u = int(x) - fa
                if k is None or k in K or w[k] <= 0: continue
                u = u if f[4] == "+" else len(s) - u - 63
                if 0 <= u and u + 63 <= len(s): K[k] = cls(s[u:u + 63].upper())
        A = np.zeros(len(w)); B = np.zeros(len(w)); EX = {}
        for q, v in z.P.items():
            if None in v["rf"]: continue
            EX[q] = z.expected(v); A += np.where(EX[q][1] > 0, v["x"], 0); B += EX[q][0]
        short = (B > 0) & (A < .5 * B); n1 = (R.M * R.M) @ w; bur = (R.M @ (w * short)); tot = R.M @ w; MG_ = magnets(t, r); wrongc = collections.Counter(); dec = np.zeros(len(w), bool); own = np.zeros(len(w), bool)
        for k, L in MG_.items():
            mi = None; tb = []
            for q, i, tr in L:
                v = z.P.get(q); y = rows[t]["SYNG"].get((q, r))
                if v is None or q not in EX or None in v["cl"]: continue
                nm_ = z.fa[i] if isinstance(i, int) else i; j = [m for m, n in zip(v["cl"], y[1:3]) if base(n) == nm_]; mi = j[0] if j else mi
                e, T2, dn, de = EX[q]; P = R.M[v["cl"][0]] + R.M[v["cl"][1]]; h = (T2 > P) & (w > 0) & (v["x"] < .5 * e); dec |= h; own |= (T2 > 0) & (w > 0); j = [m for m, x in zip(v["rf"], v["tr"]) if x == tr]; tb += [bur[m] for m in j]
            if mi is None: continue
            rk = float(((bur < bur[mi]).sum() + ((bur == bur[mi]).sum() - 1) / 2) / max(1, R.H - 1)); g = lambda x: f"{x:.3f}"
            G.append((t, r, k, len(L), R.H, int(short[R.isn].sum()), int((w[R.isn] > 0).sum()), f"{bur[mi]:.1f}", f"{np.median(bur):.1f}", f"{st.median(tb):.1f}" if tb else "", g(rk), g(bur[mi] / tot[mi]), g(float(np.median(bur / np.maximum(tot, 1e-9))))))
        few = collections.defaultdict(list)   # control: wrong sequences of the same regions that only 1 or 2 people get
        for q, i, tr in WR[t, "SYNG", r]:
            if isinstance(i, int): few[z.ids[i]].append(q)
        for k, L in few.items():
            m = next((m for m in range(R.H) if z.c2f[m] >= 0 and z.ids[z.c2f[m]] == k), None)
            if k not in MG_ and m is not None: G.append((t, r, k, -len(L), R.H, "", "", "", "", "", f"{float(((bur < bur[m]).sum() + ((bur == bur[m]).sum() - 1) / 2) / max(1, R.H - 1)):.3f}", "", ""))
        for k, x in K.items():
            if own[k]: N[t, "decisive and short of reads" if dec[k] else "other", x] += 1
        N[t, "place not found", "x"] += int((own & R.isn).sum()) - sum(own[k] for k in K)
    return N, G
if __name__ == "__main__":
    t0 = time.time(); J = collections.defaultdict(list)
    for t, p, r in WR:
        if magnets(t, r): J[t, r.split("_")[0]].append(r)
    A = [(t, c, v[i:i + 4]) for (t, c), v in J.items() for i in range(0, len(v), 4)]; N = collections.Counter(); GG = []
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for n, g in ex.map(job2, A): N.update(n); GG += g
    f = open("comp.rank.tsv", "w"); print("test", "region", "magnet", "haplotypes", "candidates", "short_syncmers", "scored_syncmers", "weight_on_short_magnet", "median_of_the_candidates", "median_of_the_true_sequences_replaced", "rank_0_lowest_1_highest", "share_of_its_weight", "median_share", sep="\t", file=f); [print(*y, sep="\t", file=f) for y in GG]
    f = open("comp.syn.tsv", "w"); C = ["run of one base of 10 or more", "tandem repeat (90% equal at a distance of 2 to 32 bases)", "GC 65% or more", "GC 30% or less", "none of these"]
    for o in (f, sys.stdout): print("test", "syncmers", "number", *C, sep="\t", file=o)
    for t in (*SIX, "all"):
        for d in ("decisive and short of reads", "other"):
            v = [sum(n for k, n in N.items() if t in (k[0], "all") and k[1:] == (d, x)) for x in C]; s = sum(v)
            for o in (f, sys.stdout): print(t, d, s, *[f"{x} ({100 * x / max(1, s):.1f}%)" for x in v], sep="\t", file=o)
    print("place not found", {k[0]: n for k, n in N.items() if k[1] == "place not found"})
    for t in (*SIX, "all"):
        c = [float(y[10]) for y in GG if t in (y[0], "all") and y[3] < 0]; print(t, "control, wrong sequences that 1 or 2 people get", len(c), "| median rank", round(st.median(c), 3) if c else "none", "lowest 10%", sum(x <= .1 for x in c), "lowest 25%", sum(x <= .25 for x in c), "upper half", sum(x > .5 for x in c))
        g = [y for y in GG if t in (y[0], "all") and y[3] > 0]; r = [float(y[10]) for y in g]; wt = [float(y[10]) for y in g for _ in range(y[3])]
        print(t, "magnets", len(g), "| rank by weight on short syncmers: median", round(st.median(r), 3), "in the lowest 10%", sum(x <= .1 for x in r), "lowest 25%", sum(x <= .25 for x in r), "upper half", sum(x > .5 for x in r), "| weighted by haplotypes: lowest 10%", sum(x <= .1 for x in wt), "lowest 25%", sum(x <= .25 for x in wt), "of", len(wt), "| magnet has less weight on them than the true sequences it replaces", sum(float(y[7]) < float(y[9]) for y in g if y[9]), "of", sum(y[9] != "" for y in g))
    print("done", round(time.time() - t0), "s")
