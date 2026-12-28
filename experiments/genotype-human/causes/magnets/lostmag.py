# SYNG, magnets that win because reads are missing: are the missing reads somewhere else in the whole read set of the person (all the reads of the CRAM of the 1000 Genomes)? Where on GRCh38 are they aligned?
# decisive syncmers = the true pair has more copies than the called pair, under half of the expected reads. We use those whose 63 bases the person's whole assembly has only in the region
# reads of the whole read set with a 31-mer that the assembly has only in the region: why-reads/scan/PERSON.full.reads, made by whyreads_targets.py, whyreads_flag.py and whyreads_scan.cpp (99 of 99 people), read only. Here we count, for every decisive syncmer, the reads with its exact 63 bases
# comparison: magnets that are the GRCh38 sequence against the other magnets. lostmag.py JOBS -> lostmag.tsv (one row per wrong haplotype), lostmag.sum.tsv, lostmag.places.tsv
import sys, collections, csv, time, os, statistics as st, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ideal; ideal.K = 63; from ideal import hashK, CODE; from refmag import *
WR_ = D0 + "why-reads"; TT = ("cmrg-hprc", "cmrg-hgsvc", "sv-hgsvc", "sv-hprc", "cmrg-new", "sv-new")
def small(a):   # one small file per person, test and region with a magnet: SYNG number, copies in the true pair, in the own two sequences, in the whole assembly, index of the 63 bases
    q, L = a; z = np.load(f"{WR_}/target/{q}.npz"); A = z["rows"]; g = z["regions"]; c = {p: np.fromfile(f, np.uint32).astype(np.int64) for p in ("hgsvc", "hprc") if os.path.exists(f := f"{WR_}/scan/{q}.{p}.c63")}; asm = c.get("hgsvc", c.get("hprc")); n = 0
    for t, r in L:
        i = np.flatnonzero(g == r)
        if len(i): B = A[(A[:, 0] == TT.index(t)) & (A[:, 8] == i[0])]; n += len(B); np.save(f"tmp/lost/{t}.{r}.{q}.npy", np.stack([B[:, 2], B[:, 3], B[:, 7], asm[B[:, 1]], B[:, 1]], 1))
    return n
def job(a):   # decisive syncmers of every wrong haplotype on a magnet with missing reads
    t, c, regs = a; W = walks(t, c, set(regs)); rows, best = allrows(); Q = sorted({q for q, r in rows[t]["SYNG"] if r in set(regs)}); D = {q: counts(t, c, q, set(regs)) for q in Q}; o = []; cs = {(x["region"], x["magnet"], x["person"]): x["class"] for x in csv.DictReader(open("hap.classes.tsv"), delimiter="\t") if x["test"] == t and x["program"] == "SYNG"}
    for r in regs:
        z = Case(t, r, W[r], {q: D[q][r] for q in Q if r in D[q]}); R = z.R; w = R.w; G = {str(z.ids[i]) for i, n in enumerate(z.fa) if n.startswith("grch38")}
        for k, L in magnets(t, r).items():
            for q, i, tr in L:
                cl = cs[r, str(k), q]; v = z.P.get(q)
                if not cl.startswith(("reads missing", "missing")) or v is None or None in v["rf"] or None in v["cl"]: continue
                ex, T2, dn, de = z.expected(v); x = v["x"]; P = R.M[v["cl"][0]] + R.M[v["cl"][1]]; m = (T2 > P) & (w > 0) & R.isn & (x < .5 * ex); u = np.zeros(len(w), bool); at = np.zeros(len(w), np.int64); y = f"tmp/lost/{t}.{r}.{q}.npy"
                if os.path.exists(y): B = np.load(y); ix = np.array([R.ix.get(int(n), -1) for n in B[:, 0]], int); s = ix >= 0; B, ix = B[s], ix[s]; at[ix] = B[:, 4]; u[ix] = (B[:, 3] == B[:, 2]) & (B[:, 2] == B[:, 1]) & (B[:, 1] == T2[ix])
                u &= m; o.append((t, r, str(k), "GRCh38" if str(k) in G else "another sequence", q, cl, int(m.sum()), int(u.sum()), x[u].sum(), ex[u].sum(), at[u]))
    return o
def places(a):   # reads of the whole read set with the exact 63 bases of the decisive syncmers of a person
    q, L = a; K63 = np.fromfile(f"{WR_}/target/{q}.k63", np.uint64).reshape(-1, 2); of = collections.defaultdict(set)
    for n, y in enumerate(L):
        for hi, lo in K63[y[10]]: x = int(hi) << 64 | int(lo); of[int(hashK(np.array([x >> 2 * (62 - i) & 3 for i in range(63)], np.uint8))[0])].add(n)
    T = np.array(sorted(of), np.uint64); F = np.zeros((len(L), 2)); C = [collections.Counter() for _ in L]; Z = []; rg = [(c, int(x) - 150, int(y)) for c, x, y in (y[1].split("_") for y in L)]
    def flush():
        s = CODE[np.frombuffer("".join(y[3] for y in Z).encode(), np.uint8)]; e = np.cumsum([0] + [len(y[3]) for y in Z]); h = hashK(s); j = np.minimum(np.searchsorted(T, h), len(T) - 1); p = np.flatnonzero(T[j] == h); i = np.searchsorted(e, p, "right") - 1; k = p + 63 <= e[i + 1]; seen = set()
        for u, b in set(zip(i[k].tolist(), T[j[p[k]]].tolist())):
            y = Z[u]; x = int(y[2])
            for n in of[b]:
                inn = y[1] == rg[n][0] and rg[n][1] <= x <= rg[n][2]; F[n, 1 - inn] += 1
                if (n, u) not in seen: seen.add((n, u)); C[n]["the region" if inn else f"{y[1]}:{x / 1e6:.1f} Mb", y[4]] += 1
    for l in open(f"{WR_}/scan/{q}.full.reads"):
        y = l.rstrip("\n").split("\t"); Z.append((y[0], y[1], y[2], y[-1].split()[0], y[3] == "0"))
        if len(Z) == 200000: flush(); Z = []
    if Z: flush()
    return [(*y[:10], *F[n], C[n]) for n, y in enumerate(L)]
if __name__ == "__main__":
    t0 = time.time(); J = collections.defaultdict(list); [J[t, r.split("_")[0]].append(r) for t, p, r in GM if p == "SYNG"]; O = []; os.makedirs("tmp/lost", exist_ok=True); rows, best = allrows(); PQ = collections.defaultdict(list); [PQ[q].append((t, r)) for t, p, r in GM if p == "SYNG" for q, r2 in rows[t]["SYNG"] if r2 == r]; miss = [q for q in PQ if not os.path.exists(f"{WR_}/scan/{q}.full.reads")]; assert not miss, miss
    with ProcessPoolExecutor(int(sys.argv[1])) as e:
        print("people", len(PQ), "rows of the regions with a magnet", sum(e.map(small, PQ.items())), round(time.time() - t0), "s", flush=True)
        for o in e.map(job, [(t, c, v[i:i + 4]) for (t, c), v in J.items() for i in range(0, len(v), 4)]): O += o
        print("wrong haplotypes with missing reads", len(O), round(time.time() - t0), "s", flush=True); B = collections.defaultdict(list); [B[y[4]].append(y) for y in O if y[7]]; R1 = [y for o in e.map(places, B.items()) for y in o]
    f = open("lostmag.tsv", "w"); print("test", "region", "magnet", "magnet_is", "person", "class", "decisive_syncmers_short", "of_these_only_in_the_region", "recruited_reads", "expected_reads", "whole_read_set_aligned_in_the_region", "whole_read_set_elsewhere", sep="\t", file=f); [print(*y[:8], *[f"{v:.0f}" for v in y[8:12]], sep="\t", file=f) for y in R1]
    def table(fn, *h): g = open(fn, "w"); fl = lambda *y: [print(*y, sep="\t", file=u) for u in (g, None)]; fl(*h); return fl
    fl = table("lostmag.sum.tsv", "test", "magnet_is", "wrong_haplotypes", "with_countable_syncmers", "decisive_syncmers", "countable", "recruited_over_expected", "whole_read_set_over_expected", "of_these_aligned_elsewhere", "haplotypes_where_half_of_the_missing_reads_are_aligned_elsewhere", "haplotypes_where_the_whole_read_set_has_half_of_the_expected_reads"); q = lambda a, b: f"{a / b:.3f}" if b else "none"
    for t in (*SIX, "all"):
        for m in ("GRCh38", "another sequence"):
            A = [y for y in O if t in (y[0], "all") and y[3] == m]; V = [y for y in R1 if t in (y[0], "all") and y[3] == m]; s = lambda i: sum(y[i] for y in V)
            if A: fl(t, m, len(A), len(V), sum(y[6] for y in A), sum(y[7] for y in A), q(s(8), s(9)), q(s(10) + s(11), s(9)), q(s(11), s(9)), sum(y[11] >= .5 * (y[9] - y[8]) for y in V), sum(y[10] + y[11] >= .5 * y[9] for y in V))
    fl = table("lostmag.places.tsv", "region", "test", "magnet_is", "wrong_haplotypes", "expected_reads", "recruited", "aligned_in_the_region", "aligned_elsewhere", "reads_elsewhere", "of_these_mapping_quality_0", "first_places"); X = collections.defaultdict(list); [X[y[1], y[0], y[3]].append(y) for y in R1]
    for k, L in sorted(X.items(), key=lambda x: -sum(y[11] for y in x[1])):
        c = sum((y[12] for y in L), collections.Counter()); el = collections.Counter(); [el.update({k2[0]: n}) for k2, n in c.items() if k2[0] != "the region"]; s = lambda i: round(sum(y[i] for y in L)); fl(*k, len(L), s(9), s(8), s(10), s(11), sum(el.values()), sum(n for k2, n in c.items() if k2[0] != "the region" and k2[1]), "; ".join(f"{a} {b}" for a, b in el.most_common(3)))
    print("done", round(time.time() - t0), "s")
