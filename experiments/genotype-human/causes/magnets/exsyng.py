# SYNG, magnets with extra reads (the classes with extra reads of final.py): at which other places of GRCh38 are the exact 63 bases of the decisive extra syncmers? SYNG has one index per chromosome, so its mask does not see the other chromosomes
# control: the other scored syncmers of the called pair, whose reads are not extra. exsyng.py JOBS -> exsyng.tsv (one row per wrong haplotype), exsyng.regions.tsv
import sys, collections, csv, time, tarfile, glob, io, statistics as st, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ideal, slib; ideal.K = 63; from ideal import hashK, CODE; from magsyng import *; from goodmat import RD, seqs
FA = "/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/download/ref/GRCh38.primary_assembly.genome.fa"
code = lambda s: CODE[np.frombuffer(s.encode(), np.uint8)]
def job(a):   # reads and hashes of the decisive extra syncmers and of the control, per person
    t, c, L = a; regs = {r for r, _, _ in L}; W = walks(t, c, regs); PT = PANEL.get(t, t); P0 = {}; o = []; Q = {q for _, q, _ in L}; D = {q: counts(t, c, q, regs) for q in Q}
    with tarfile.open(sorted(glob.glob(f"{slib.D}/pos/{PT}/{c}.*.tar.gz"))[0]) as T:
        for m in T:
            r = next((r for r in regs if m.name.endswith(r + ".tsv")), None)
            if r: P0[r] = [l.rstrip("\n").split("\t") for l in io.TextIOWrapper(T.extractfile(m)) if l[0] == "W"]
    for r in regs:
        z = Case(t, r, W[r], {q: D[q][r] for q in Q if r in D[q]}); R = z.R; w = R.w; S = seqs(RD[PT], c, r); K = {}
        for f in P0[r]:
            i = next((i for i, y in enumerate(R.names) if y[0] == f[1] and y[1] == int(f[2])), None)
            if i is None or z.c2f[i] < 0: continue
            n = z.fa[z.c2f[i]]; fa = split(n)[1]; s = S[n]; h = hashK(code(s))
            for y in f[5].split(","):
                k, x = y.split(":"); k = R.ix.get(abs(int(k))); u = int(x) - fa
                if k is None or k in K or w[k] <= 0: continue
                u = u if f[4] == "+" else len(s) - u - 63
                if 0 <= u < len(h): K[k] = int(h[u])
        for r2, q, cl in L:
            if r2 != r: continue
            v = z.P[q]; ex, T2, dn, de = z.expected(v); x = v["x"]; P = R.M[v["cl"][0]] + R.M[v["cl"][1]]; qq = float((w * T2 * T2).sum()); xq = float((w * x * T2).sum()); D1 = w * (x * (P - T2) / xq - (P * P - T2 * T2) / (2 * qq)) if xq else w; big = x > 1.5 * ex + .5 * max(dn, 1); g = R.isn & (w > 0) & (P > T2); E = np.flatnonzero(g & big & (D1 > 1e-12)); C = np.flatnonzero(R.isn & (w > 0) & (P > 0) & ~big)
            o.append((t, r, q, cl, [(K.get(k), float(x[k] - ex[k])) for k in E], [K.get(k) for k in C], dn))
    return o
def scan(a):   # places of the hashes on one sequence of GRCh38
    n, ln, off, lb, lw, H = a; H = np.array(H, np.uint64); o = []; f = open(FA, "rb"); f.seek(off); s = CODE[np.frombuffer(f.read(ln + (ln // lb + 1) * (lw - lb)).replace(b"\n", b"")[:ln], np.uint8)]; assert len(s) == ln
    for i in range(0, ln - 62, 5_000_000):
        h = hashK(s[i:i + 5_000_062]); j = np.minimum(np.searchsorted(H, h), len(H) - 1); m = np.flatnonzero(H[j] == h); o += [(int(H[j[u]]), n, i + int(u)) for u in m]
    return o
if __name__ == "__main__":
    t0 = time.time(); J = collections.defaultdict(list); NH = collections.Counter()
    for x in csv.DictReader(open("hap.classes.tsv"), delimiter="\t"):
        if x["program"] == "SYNG" and x["class"].startswith(("extra", "missing")): k = (x["test"], x["region"], x["person"], x["class"]); NH[k] += 1; J[x["test"], x["region"].split("_")[0]].append((x["region"], x["person"], x["class"])) if NH[k] == 1 else None
    with ProcessPoolExecutor(int(sys.argv[1])) as e:
        O = [y for o in e.map(job, [(*k, L) for k, L in J.items()]) for y in o]; H = sorted({h for y in O for h, _ in y[4] if h is not None} | {h for y in O for h in y[5] if h is not None}); print("people x regions", len(O), "different syncmers", len(H), round(time.time() - t0), "s", flush=True); at = collections.defaultdict(list)
        for o in e.map(scan, [(f[0], *map(int, f[1:5]), H) for f in (l.split("\t") for l in open(FA + ".fai"))]):
            for h, n, i in o: at[h].append((n, i))
    print("places on GRCh38", sum(map(len, at.values())), round(time.time() - t0), "s", flush=True); F = open("exsyng.tsv", "w"); print("test", "region", "person", "class", "haplotypes", "decisive_extra_syncmers", "extra_reads_per_copy_of_depth_median", "share_with_another_place_on_GRCh38", "share_only_on_other_chromosomes", "share_of_the_extra_reads_on_them", "control_syncmers", "control_share_with_another_place", "place_with_most_extra_reads", sep="\t", file=F); G = collections.defaultdict(list)
    for t, r, q, cl, E, C, dn in O:
        c, a, b = r.split("_"); a, b = int(a) - 1000, int(b) + 1000; oth = lambda h: [(n, i) for n, i in at.get(h, ()) if n != c or not a <= i <= b]; E = [(oth(h), u) for h, u in E if h is not None]; C = [oth(h) for h in C if h is not None]; pl = collections.Counter()
        for p, u in E:
            for n, i in {(n, i // 1_000_000) for n, i in p}: pl[f"{n}:{i}-{i + 1} Mb"] += u
        s = sum(u for _, u in E); y = (len(E), st.median(u for _, u in E) / max(dn, 1) if E else 0, sum(bool(p) for p, _ in E) / max(1, len(E)), sum(bool(p) and all(n != c for n, _ in p) for p, _ in E) / max(1, len(E)), sum(u for p, u in E if p) / max(s, 1e-9), len(C), sum(map(bool, C)) / max(1, len(C))); m = pl.most_common(1); print(t, r, q, cl, NH[t, r, q, cl], y[0], *[f"{u:.3f}" for u in y[1:5]], y[5], f"{y[6]:.3f}", m[0][0] if m else "", sep="\t", file=F); G[r, t].append((NH[t, r, q, cl], y, pl))
    F = open("exsyng.regions.tsv", "w"); h = ("region", "test", "wrong_haplotypes", "decisive_extra_syncmers_median", "extra_reads_over_depth_median", "share_with_another_place_on_GRCh38_median", "share_of_the_extra_reads_on_them_median", "control_share_median", "haplotypes_with_most_extra_reads_on_them", "place_with_most_extra_reads"); print(*h, sep="\t", file=F); A = [0, 0]
    for (r, t), L in sorted(G.items(), key=lambda y: -sum(x[0] for x in y[1])):
        md = lambda i: st.median(y[i] for _, y, _ in L); n = sum(x[0] for x in L); k = sum(x[0] for x in L if x[1][4] >= .5); pl = sum((x[2] for x in L), collections.Counter()).most_common(1); A[0] += n; A[1] += k; row = (r, t, n, md(0), f"{md(1):.2f}", f"{md(2):.3f}", f"{md(4):.3f}", f"{md(6):.3f}", k, pl[0][0] if pl else ""); print(*row, sep="\t", file=F); print(*row, sep="\t") if n >= 5 else None
    print("wrong haplotypes", A[0], "with half or more of the extra reads on syncmers that have another place on GRCh38", A[1], "done", round(time.time() - t0), "s")
