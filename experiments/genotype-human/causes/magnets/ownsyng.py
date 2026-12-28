# SYNG, the two tests with new people: who wins with perfect reads of the person's own two sequences? The person is not in the panel, so the panel sequence with the best QV can have pieces that the person lacks, and the magnet can have pieces of the person that the best one lacks.
# own copies = syncmers and pairs of the panel index found in the person's two assembled sequences. Class of every wrong haplotype on a magnet: "the score prefers the magnet with perfect reads", or the reads decide (missing, extra, either, both, as magsyng.py but with the own copies as expectation)
# ownsyng.py JOBS -> ownsyng.tsv
import sys, collections, io, tarfile, glob, time, statistics as st, numpy as np
from concurrent.futures import ProcessPoolExecutor
import slib; from magsyng import *; from goodmat import RD, seqs
OWN = {"cmrg-new": "cmrg-hprc", "sv-new": "sv-hgsvc"}; RCT = str.maketrans("ACGTN", "TGCAN"); rc = lambda s: s.translate(RCT)[::-1]
def job6(a):
    t, c, regs = a; W = walks(t, c, set(regs)); rows, best = allrows(); Q = sorted({q for q, r in rows[t]["SYNG"] if r in set(regs)}); D = {q: counts(t, c, q, set(regs)) for q in Q}; PT = PANEL[t]; o = []; P0 = {}; chk = collections.Counter()
    with tarfile.open(sorted(glob.glob(f"{slib.D}/pos/{PT}/{c}.*.tar.gz"))[0]) as T:
        for m in T:
            r = next((r for r in regs if m.name.endswith(r + ".tsv")), None)
            if r: P0[r] = [l.rstrip("\n").split("\t") for l in io.TextIOWrapper(T.extractfile(m)) if l[0] == "W"]
    for r in regs:
        z = Case(t, r, W[r], {q: D[q][r] for q in Q if r in D[q]}); R = z.R; w = R.w; S = seqs(RD[PT], c, r); O = seqs(RD[OWN[t]], c, r); K = {}
        for f in P0[r]:   # 63 bases on the strand of GRCh38 -> signed syncmer
            i = next((i for i, y in enumerate(R.names) if y[0] == f[1] and y[1] == int(f[2])), None)
            if i is None or z.c2f[i] < 0: continue
            n = z.fa[z.c2f[i]]; _, fa, fb = split(n); s = S[n]
            for y in f[5].split(","):
                k, x = y.split(":"); k = int(k) if f[4] == "+" else -int(k); u = int(x) - fa; u = u if f[4] == "+" else len(s) - u - 63   # walks follow the contig, the sequences follow GRCh38
                if 0 <= u and u + 63 <= len(s): h = s[u:u + 63]; K[h if k > 0 else rc(h)] = abs(k)
        IN = set(K.values()); ins = np.array([(k in IN) if isinstance(k, int) else abs(k[0]) in IN and abs(k[1]) in IN for k in R.keys])   # features inside of the sequences of the FASTA file, the index has a few more bases at the two ends
        def vec(s):   # copies of every scored feature in a sequence
            wk = []
            for u in range(len(s) - 62):
                h = s[u:u + 63]; k = K.get(h)
                if k: wk.append(k); continue
                k = K.get(rc(h))
                if k: wk.append(-k)
            v = np.zeros(len(R.keys))
            for k, n in feats(wk).items():
                if k in R.ix: v[R.ix[k]] += n
            return v
        for i in range(0, R.H, 25):   # check on panel sequences: copies found here against the copies of the index
            if z.c2f[i] >= 0: v = vec(S[z.fa[z.c2f[i]]]); h = ins & ((v > 0) | (R.M[i] > 0)); chk["features"] += int(h.sum()); chk["equal"] += int((h & (v == R.M[i])).sum())
        VO = {}; done = {}
        for k, L in magnets(t, r).items():
            for q, i, tr in L:
                v = z.P.get(q)
                if v is None or None in v["rf"] or None in v["cl"]: o.append((t, r, k, q, "no true pair among the candidates")); continue
                if q in done: o.append((t, r, k, q, *done[q])); continue
                for n in v["tr"]:
                    if n not in VO: VO[n] = vec(O[n])
                ex, T2, dn, de = z.expected(v); U = np.where(ins, VO[v["tr"][0]] + VO[v["tr"][1]], T2); x = v["x"]; d = np.where(R.isn, dn, de); e = U * d; P = R.M[v["cl"][0]] + R.M[v["cl"][1]]; a_, b_ = tuple(v["cl"]), tuple(v["rf"]); ws = w > 0; df = (P != T2) & ws
                win = lambda X: (lambda c2: c2 is not None and bool(c2[0][b_] >= c2[0][a_] - 1e-12))(R.score(X, z.W0)); lo = max(dn, 1); short, extra = ws & (x < .5 * e), ws & (x > 1.5 * e + .5 * lo); f = lambda m: np.where(m, e, x); to, co = df & (T2 > P), df & (P > T2)
                if not df.any(): c_ = "no scored difference"
                elif win(x): c_ = "true pair wins here"
                elif not win(e): c_ = "the score prefers the magnet with perfect reads"
                else: a1, a2, a3 = win(f(short)), win(f(extra)), win(f(short | extra)); c_ = "reads missing" if a1 and not a2 else "extra reads" if a2 and not a1 else "either" if a1 else "both" if a3 else "small deviations of the depth"
                n1 = to & (x < .5 * ex) & R.isn; n2 = co & (x > 1.5 * ex + .5 * lo) & R.isn; done[q] = (c_, int(n1.sum()), int((n1 & (U == 0)).sum()), int(n2.sum()), int((n2 & (U > 0)).sum())); o.append((t, r, k, q, *done[q]))
    return o, chk
if __name__ == "__main__":
    t0 = time.time(); J = collections.defaultdict(list)
    for t, p, r in WR:
        if t in OWN and magnets(t, r): J[t, r.split("_")[0]].append(r)
    A = [(t, c, v[i:i + 3]) for (t, c), v in J.items() for i in range(0, len(v), 3)]; O = []; K = collections.Counter()
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for o, k in ex.map(job6, A): O += o; K.update(k)
    F = open("ownsyng.tsv", "w"); print("test", "region", "magnet", "person", "class", "short_syncmers_only_true_pair", "of_these_not_in_the_person", "extra_syncmers_only_magnet", "of_these_in_the_person", sep="\t", file=F); [print(*y, sep="\t", file=F) for y in O]
    print("check on panel sequences: features", K["features"], "with the same copies", K["equal"])
    for t in OWN:
        v = [y for y in O if y[0] == t]; print(t, len(v), dict(collections.Counter(y[4] for y in v).most_common())); u = {(y[1], y[3]): y for y in v if len(y) > 5}.values()
        print("   people x regions", len(u), "| short syncmers of the best panel pair", sum(y[5] for y in u), "that the person does not have", sum(y[6] for y in u), "| extra syncmers of the magnet", sum(y[7] for y in u), "that the person has", sum(y[8] for y in u))
    print("done", round(time.time() - t0), "s")
