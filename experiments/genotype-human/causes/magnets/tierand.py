# FastGA, wfmash, COSIGT: how much of the repetition of the wrong sequences comes from the name order? For every person of every region we take the pairs with the same scored features as the called pair (a tie) and choose the first name (as the programs do), the last name, or one at random (100 draws). We count the wrong haplotypes that fall on a sequence wrong in 3 or more people, as in perm.py
# tierand.py JOBS -> tierand.tsv
import sys, collections, pickle, time, statistics as st, numpy as np
from concurrent.futures import ProcessPoolExecutor
from maggraph import *
ND = 100
def onejob(a):
    t, p, r = a; z = CaseG(t, p, r); h = hashes(z); H = len(h); PS = h[:, None] + h[None, :]; up = np.triu(np.ones((H, H), bool)); G1 = {tn: np.array([z.g1(i, tn) for i in range(H)]) for v in z.P.values() for tn in v["tr"]}; can = {tn: bool(z.o[tn][0].any()) or not z.new for tn in G1}; idc = np.array([z.ids[i] if i >= 0 else -1 for i in z.c2f]); g = np.random.default_rng(3); ch = {k: [] for k in ("first", "last", *range(ND))}; o = collections.Counter()
    def wrong(pr, v):   # wrong haplotypes of a pair: classes of the sequences
        i, j = pr; a, b = v["tr"]; s, c = [(i, a), (j, b)], [(i, b), (j, a)]; f = lambda q: sum(bool(G1[tn][k]) for k, tn in q); q = c if f(c) > f(s) else s; return [idc[k] for k, tn in q if not G1[tn][k] and can[tn]]
    for q, v in z.P.items():
        i, j = v["cl"]
        if i is None or j is None: o["not in the graph"] += 1; continue
        T = [tuple(x) for x in np.argwhere((PS == PS[i, j]) & up)]; ks = sorted(T, key=z.key); o["people"] += 1; o["tied"] += len({tuple(sorted((idc[x], idc[y]))) for x, y in T}) > 1; o["call is the first name"] += sorted(ks[0]) == sorted((i, j)); w = {}
        for n, pr in (("first", ks[0]), ("last", ks[-1]), *((k, T[g.integers(len(T))]) for k in range(ND))):
            if pr not in w: w[pr] = wrong(pr, v)
            ch[n].append((q, w[pr]))
    res = {}
    for n, L in ch.items():
        S = collections.defaultdict(set); c = collections.Counter()
        for q, W in L:
            for k in W: S[k].add(q); c[k] += 1
        res[n] = (sum(c.values()), sum(c[k] for k in S if len(S[k]) >= 3))
    return t, p, o, res
if __name__ == "__main__":
    t0 = time.time(); rows, best = allrows(); A = sorted({(t, p, r) for t in SIX for p in ("FastGA", "wfmash", "COSIGT") for (s, r), y in rows[t][p].items()}, key=lambda k: int(k[2].split("_")[1]) - int(k[2].split("_")[2])); X = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0])); O = collections.defaultdict(collections.Counter)
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for t, p, o, res in x.map(onejob, A):
            O[t, p].update(o)
            for n, (a, b) in res.items(): X[t, p][n][0] += a; X[t, p][n][1] += b
    f = open("tierand.tsv", "w"); H = ("test", "program", "sample_regions", "calls_tied_with_another_sequence_pair", "calls_that_are_the_first_name", "wrong_first_name", "on_magnets_first_name", "wrong_last_name", "on_magnets_last_name", "wrong_random_of_the_tie", "on_magnets_random_of_the_tie", "sd"); print(*H, sep="\t", file=f); print(*H, sep="\t")
    for k in sorted(X, key=lambda k: (SIX.index(k[0]), k[1])):
        v = X[k]; R = [v[n] for n in range(ND)]; y = (*k, O[k]["people"], O[k]["tied"], O[k]["call is the first name"], *v["first"], *v["last"], f"{st.mean(a for a, _ in R):.1f}", f"{st.mean(b for _, b in R):.1f}", f"{st.pstdev([b for _, b in R]):.1f}"); print(*y, sep="\t", file=f); print(*y, sep="\t")
    print("done", round(time.time() - t0), "s")
