# SYNG, one region: the syncmers that push a magnet over the true pair, joined into stretches of the true sequence. For every stretch: place on GRCh38, bases, GC, longest run of one base, period of a tandem repeat, reads over expected reads in the wrong people, in the right people and in the people of the region that carry it, copies of the magnet
# stretch.py TEST REGION
import sys, io, tarfile, glob, statistics as st, collections, re
import os
from concurrent.futures import ProcessPoolExecutor
import slib; from s2 import *; from goodmat import RD, seqs; from diffs0 import lift, period
t, r = sys.argv[1:3]; c = r.split("_")[0]; g0 = int(r.split("_")[1]); PT = PANEL.get(t, t)
if __name__ == "__main__":
    with ProcessPoolExecutor(int(os.environ["J"])) as ex: z = cases(t, [r], ex)[r]
    R = z.R; S = seqs(RD[PT], c, r); ref = next(v for k, v in S.items() if k.startswith("grch38#")); names = z.fa
    T = tarfile.open(sorted(glob.glob(f"{slib.D}/pos/{PT}/{c}.*.tar.gz"))[0]); m = next(x for x in T if x.name.endswith(r + ".tsv")); PW = [l.rstrip("\n").split("\t") for l in io.TextIOWrapper(T.extractfile(m)) if l[0] == "W"]
    pos = {(f[1], int(f[2])): (f[4], int(f[3]), [(abs(int(y.split(":")[0])), int(y.split(":")[1])) for y in f[5].split(",")]) for f in PW}; up = {}; where = {}
    def place(i):   # syncmer -> positions on GRCh38 through candidate i
        if i in where: return where[i]
        cn, a, b, _ = R.names[i]; n = names[z.c2f[i]]; _, fa, fb = split(n); s = S[n]; sd = pos[cn, a][0]; L = lift(s, ref); o = collections.defaultdict(list); fwd = None
        for k, x in pos[cn, a][2]:
            u = x - fa
            if not (0 <= u and u + 63 <= len(s)): continue
            if sd == "-": u = len(s) - u - 63   # the panel sequence is on the strand of GRCh38
            o[k].append((g0 + L[max(0, u)], u))
        where[i] = o; return o
    D1 = collections.defaultdict(lambda: [0., 0, 0., 0., "T"]); W0 = z.W0; mag = collections.Counter(); nb = 0; dep = {}
    for q, v in z.P.items():
        e, T2, dn, de = z.expected(v); dep[q] = (T2, dn, de)
        if not v["bad"]: continue
        P = R.M[v["cl"][0]] + R.M[v["cl"][1]]; x = v["x"]; w = R.w; qq = float((w * T2 * T2).sum()); xq = float((w * x * T2).sum()); d = w * (x * (P - T2) / xq - (P * P - T2 * T2) / (2 * qq)); nb += 1
        for i in v["cl"]:
            if not any(z.g1(i, a) for a in v["tr"]): mag[i] += 1
        for k in np.flatnonzero((d > 1e-12) & R.isn): u = D1[k]; u[0] += d[k]; u[1] += 1; u[2] += x[k]; u[3] += e[k] if T2[k] > P[k] else dn * P[k]; u[4] = "T" if T2[k] > P[k] else "C"
    print(t, r, "people", len(z.P), "wrong", nb, "| wrong sequences called:", [(names[z.c2f[i]].split(":")[0], n) for i, n in mag.most_common(5)])
    tot = sum(u[0] for u in D1.values()); G = collections.defaultdict(list)   # bins of 50 bases of GRCh38, through any candidate that carries the syncmer
    for k, u in D1.items():
        i = next(i for i in range(R.H) if R.M[i, k] > 0); pl = place(i).get(R.keys[k]); G[(pl[0][0] // 100 * 100 if pl else -1)].append((k, u, i, pl))
    right = [q for q, v in z.P.items() if not v["bad"]]; wrong = [q for q, v in z.P.items() if v["bad"]]
    def ratio(Q, ks):   # reads over expected on these syncmers in the people whose true pair carries them
        a = b = 0.; n = 0
        for q in Q:
            T2, dn, de = dep[q]; h = [k for k in ks if T2[k] > 0]
            if h: a += z.P[q]["x"][h].sum(); b += dn * T2[h].sum(); n += 1
        return f"{a / b:.2f} ({n} people)" if b else "no carrier"
    def absent(Q, ks):   # reads per copy depth on these syncmers in the people whose true pair does not carry them
        a = []
        for q in Q: T2, dn, de = dep[q]; h = [k for k in ks if T2[k] == 0]; a += [z.P[q]["x"][h].sum() / len(h) / dn] if h and dn else []
        return f"{st.mean(a):.2f} ({len(a)} people)" if a else "all carry"
    for b, L in sorted(G.items(), key=lambda y: -sum(u[0] for _, u, _, _ in y[1]))[:14]:
        ks = [k for k, *_ in L]; k, u, i, pl = max(L, key=lambda y: y[1][0]); n = names[z.c2f[i]]; x = pl[0][1] if pl else 0; s = S[n][max(0, min(p[0][1] for _, _, j, p in L if p and j == i)):max(p[0][1] for _, _, j, p in L if p and j == i) + 63] if pl else ""
        print(f"  {c}:{b} syncmers {len(L)} side {collections.Counter(u[4] for _, u, _, _ in L).most_common(2)} share of the push {sum(u[0] for _, u, _, _ in L) / tot:.3f} | people pushed {len(wrong) and max(u[1] for _, u, _, _ in L)} | carried by {int(np.median([(R.M[:, k] > 0).sum() for k in ks]))} of {R.H} | stretch {len(s)} bases GC {sum(y in 'GC' for y in s) / max(1, len(s)):.2f} longest run {max((len(m.group()) for m in re.finditer(r'(.)\1*', s)), default=0)} period {period(s)} | reads/expected on the carriers: wrong people {ratio(wrong, ks)}, right people {ratio(right, ks)} | reads/copy depth in people without it: wrong {absent(wrong, ks)}, right {absent(right, ks)}")
