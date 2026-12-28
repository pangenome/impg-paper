# GRCh38 as a magnet. The reads of every person were recruited by their alignment to GRCh38. (1) wrong haplotypes on the GRCh38 sequence of the region against 1 / number of different sequences, control: the CHM13 sequence, that nobody used to recruit reads
# (2) reads over expected reads on the scored pieces (syncmers or nodes) of the true pair that only one of the two references has, and reads over depth on the pieces that the true pair lacks, in every region with a magnet
# (3) the pieces that the true pair has more of than the called wrong pair: of those short of reads (under half of the expected) and of the others, how many does GRCh38 lack, how many does CHM13 lack
# refmag.py JOBS -> refmag.count.tsv, refmag.reads.tsv (sums), refmag.regions.tsv (one row per region, program and test)
import sys, collections, pickle, time, csv, numpy as np
from concurrent.futures import ProcessPoolExecutor
import maggraph; from g2 import CaseG; from magsyng import *
WA = pickle.load(open(D0 + "why-magnets/wrong.pkl", "rb"))
def where_(names): return [np.array([n.lower().startswith(p) for n in names]) for p in ("grch38", "chm13")]
def lack(o, k, has, x, ex, T2, P, w, ln):   # called pair P of a wrong person on a magnet
    to = (T2 > P) & (w > 0)
    for n, m in (("short", to & (x < .5 * ex)), ("not short", to & (x >= .5 * ex))): o[(*k, "pieces that the called pair lacks, " + n)] += np.array([ln[m].sum(), ln[m & ~has[0]].sum(), ln[m & ~has[1]].sum(), ln[m & ~has[0] & has[1]].sum(), ln[m & has[0] & ~has[1]].sum(), 0], float)
def add(o, k, has, x, ex, T2, d, w, ln):   # has: (piece in GRCh38, piece in CHM13)
    for n, m in (("in both", has[0] & has[1]), ("only in GRCh38", has[0] & ~has[1]), ("only in CHM13", ~has[0] & has[1]), ("in none", ~has[0] & ~has[1])):
        a, b = m & (w > 0) & (T2 > 0), m & (w > 0) & (T2 == 0)
        o[(*k, n)] += np.array([(x * ln)[a].sum(), (ex * ln)[a].sum(), ln[a].sum(), ln[a & (x < .5 * ex)].sum(), (x * ln)[b].sum(), d * ln[b].sum()], float)
def job(a):
    t, c, regs = a; o = collections.defaultdict(lambda: np.zeros(6)); W = walks(t, c, set(regs)); rows, best = allrows(); Q = sorted({q for q, r in rows[t]["SYNG"] if r in set(regs)}); D = {q: counts(t, c, q, set(regs)) for q in Q}
    for r in regs:
        z = Case(t, r, W[r], {q: D[q][r] for q in Q if r in D[q]}); R = z.R; g, h = where_([y[0] for y in R.names])
        if not g.any() or not h.any(): continue
        has = ((R.M[g] > 0).any(0), (R.M[h] > 0).any(0)); w = R.w * R.isn; k = (t, "SYNG", r); on = {q for L in magnets(t, r).values() for q, _, _ in L}
        for q, v in z.P.items():
            if None in v["rf"]: continue
            ex, T2, dn, de = z.expected(v); add(o, k, has, v["x"], ex, T2, max(dn, 1), w, np.ones(len(w))); q in on and None not in v["cl"] and lack(o, k, has, v["x"], ex, T2, R.M[v["cl"][0]] + R.M[v["cl"][1]], w, np.ones(len(w)))
    return dict(o)
def jobg(a):
    t, p, r = a; o = collections.defaultdict(lambda: np.zeros(6)); z = CaseG(t, p, r); g, h = where_(z.names)
    if g.any() and h.any():
        has = ((z.M[g] > 0).any(0), (z.M[h] > 0).any(0)); on = {q for L in maggraph.magnets(t, p, r).values() for q, _, _ in L}
        for q, v in z.P.items():
            if v["x"] is None or None in v["rf"]: continue
            ex, T2, d = z.expected(v); add(o, (t, p, r), has, v["x"], ex, T2, d, z.w, z.ln); q in on and None not in v["cl"] and lack(o, (t, p, r), has, v["x"], ex, T2, z.M[v["cl"][0]] + z.M[v["cl"][1]], z.w, z.ln)
    return dict(o)
GM = {}; N = collections.Counter()   # is GRCh38 a magnet of the region?
for (t, p, r), L in WA.items():
    names, ln, ids, _ = good(PANEL.get(t, t))[r]; A = [{ids[i] for i, n in enumerate(names) if n.startswith(x)} for x in ("grch38", "chm13")]; g = collections.defaultdict(set); H = len(set(list(ids)))
    for s, i, tr in L: g[ids[i] if isinstance(i, int) else i].add(s)
    big = {k for k, v in g.items() if len(v) >= 3}
    if big: GM[t, p, r] = "GRCh38 is a magnet" if A[0] & big else "another magnet"
    for s, i, tr in L:
        k = ids[i] if isinstance(i, int) else i; N[t, p, "wrong"] += 1; N[t, p, "on magnets"] += k in big; [N.update({(t, p, n + " expected"): len(a) / H, (t, p, n): int(k in a), (t, p, n + " as a magnet"): int(k in a & big)}) for n, a in zip(("GRCh38", "CHM13"), A)]
if __name__ == "__main__":
    t0 = time.time(); H = ("wrong", "GRCh38", "GRCh38 expected", "CHM13", "CHM13 expected", "on magnets", "GRCh38 as a magnet", "CHM13 as a magnet"); f = open("refmag.count.tsv", "w")
    for o in (f, None): print("program", "test", *[h.replace(" ", "_") for h in H], sep="\t", file=o)
    for p in PROG:
        for t in (*SIX, "all"): y = [sum(n for k, n in N.items() if k[1:] == (p, h) and t in (k[0], "all")) for h in H]; [print(p, t, *[f"{v:.1f}" if "expected" in h else v for h, v in zip(H, y)], sep="\t", file=o) for o in (f, None) if o or t == "all"]
    J = collections.defaultdict(list); [J[t, r.split("_")[0]].append(r) for t, p, r in GM if p == "SYNG"]; A = [(t, c, v[i:i + 4]) for (t, c), v in J.items() for i in range(0, len(v), 4)]; S = collections.defaultdict(lambda: np.zeros(6))
    with ProcessPoolExecutor(int(sys.argv[1])) as e:
        for fn, L in ((job, A), (jobg, sorted((k for k in GM if k[1] in ("FastGA", "wfmash", "COSIGT")), key=lambda k: int(k[2].split("_")[1]) - int(k[2].split("_")[2])))):
            for o in e.map(fn, L):
                for k, y in o.items(): S[k] += y
            print(fn.__name__, round(time.time() - t0), "s", flush=True)
    f = open("refmag.regions.tsv", "w"); print("program", "test", "region", "magnet", "reads_over_expected_only_in_GRCh38", "reads_over_expected_only_in_CHM13", "pieces_only_in_GRCh38", "pieces_only_in_CHM13", "reads_over_depth_where_the_true_pair_lacks_the_piece_only_in_GRCh38", "only_in_CHM13", sep="\t", file=f); V = collections.defaultdict(list); T = collections.defaultdict(lambda: np.zeros(6))
    for (t, p, r) in sorted({k[:3] for k in S}):
        a, b = S[t, p, r, "only in GRCh38"], S[t, p, r, "only in CHM13"]; g = GM[t, p, r]; q = lambda u, v: u / v if v else None; y = (q(a[0], a[1]), q(b[0], b[1]), a[2], b[2], q(a[4], a[5]), q(b[4], b[5])); print(p, t, r, g, *["" if u is None else f"{u:.3f}" if n not in (2, 3) else int(u) for n, u in enumerate(y)], sep="\t", file=f)
        for t2 in (t, "all"): V[p, t2, g].append(y); [T.__setitem__((p, t2, g, k[3]), T[p, t2, g, k[3]] + v) for k, v in S.items() if k[:3] == (t, p, r)]
    f = open("refmag.reads.tsv", "w"); fl = lambda o, *y: [print(*y, sep="\t", file=u) for u in (f, None) if u or o]
    fl(1, "program", "test", "regions", "pieces", "true_pair_pieces", "reads_over_expected", "share_short_of_reads", "reads_over_depth_on_pieces_that_the_true_pair_lacks"); od = lambda k: (PROG.index(k[0]), k[2], (*SIX, "all").index(k[1]))
    for k in sorted(T, key=lambda k: (*od(k), k[3])):
        y = T[k]
        if not k[3].startswith("pieces"): fl(k[1] == "all", *k[:1], k[1], k[2], k[3], int(y[2]), f"{y[0] / max(y[1], 1e-9):.3f}", f"{y[3] / max(y[2], 1):.3f}", f"{y[4] / max(y[5], 1e-9):.3f}")
    for k in sorted(V, key=od):   # regions with pieces of both kinds
        L = [y for y in V[k] if y[0] is not None and y[1] is not None]; M = [y for y in V[k] if y[4] is not None and y[5] is not None]; md = lambda L, i: f"{np.median([y[i] for y in L]):.3f}" if L else "none"
        fl(k[1] == "all", *k, f"regions {len(L)}: reads over expected, median only in GRCh38 {md(L, 0)}, only in CHM13 {md(L, 1)}, higher in {sum(y[0] > y[1] for y in L)}, lower in {sum(y[0] < y[1] for y in L)} | true pair lacks the piece, regions {len(M)}: reads over depth {md(M, 4)} and {md(M, 5)}, higher in {sum(y[4] > y[5] for y in M)}, lower in {sum(y[4] < y[5] for y in M)}")
    for k in sorted(T, key=lambda k: (*od(k), k[3])):
        y = T[k]
        if k[3].startswith("pieces"): fl(k[1] == "all", *k, int(y[0]), f"GRCh38 lacks {100 * y[1] / max(y[0], 1):.1f}%, CHM13 lacks {100 * y[2] / max(y[0], 1):.1f}%, only GRCh38 lacks {100 * y[3] / max(y[0], 1):.1f}%, only CHM13 lacks {100 * y[4] / max(y[0], 1):.1f}%")
    print("done", round(time.time() - t0), "s")
