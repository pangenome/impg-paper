# as origin.py, on all six tests and without the aligner: of the reads on the decisive extra nodes of the magnet, which part are exact copies of 150 bases of the person's own two sequences, which part exact copies of another panel sequence only, and which part differs from every panel sequence (the rest)
# an exact read counts once, divided among all the places of the panel with the same 150 bases (gfainject --alt-hits, gafpack --weight-queries). Control: all reads of the region of the same person. Checked against origin.py on the CMRG tests (sums at the end)
# exactorigin.py JOBS OUT PROGRAMS -> OUT.tsv, OUT.classes.tsv
from origin import *
def cover(s, j, n):   # reads per base of every node, from the places j of the exact reads
    W = np.zeros(s.T + 1); W[s.ok + 1] = (np.bincount(j, minlength=len(s.u)) / s.n)[s.inv]; c = np.cumsum(W); W = c[1:].copy(); W[K:] -= c[1:-K]; d = np.concatenate(([0.], np.cumsum(W))); return np.bincount(s.st, d[s.e[1:]] - d[s.e[:-1]], n) / s.ln
def job(a):
    t, p, r, Q = a; z = CaseG(t, p, r, set(Q)); E_ = {}; w = z.w; o = []
    for q in Q:
        v = z.P[q]; x = v["x"]; ex, T2, d = z.expected(v); P = z.M[v["cl"][0]] + z.M[v["cl"][1]]; qq = float((w * T2 * T2).sum()); xq = float((w * x * T2).sum()); D1 = w * (x * (P - T2) / xq - (P * P - T2 * T2) / (2 * qq)); E = np.flatnonzero((P > T2) & (w > 0) & (x > 1.5 * ex + .5 * d) & (D1 > 1e-12)); E_[q] = (E, D1[E] / D1[E].sum() if len(E) else None, x)
        if not len(E): o.append((t, p, r, q, 0))
    if len(o) == len(Q): return o
    s = Spell(z); O = seqs(RD[OWN[t]], r.split("_")[0], r); H = lambda x: hashK(CODE[np.frombuffer(x.encode(), np.uint8)])
    for q, (E, sh_, x) in E_.items():
        if not len(E): continue
        R = {}; h = None
        for fn in files(t, r, q):
            for l in gzip.open(fn, "rt"):
                if l[0] == ">": h = l[1:].split()[0]
                else: R[h] = R.get(h, "") + l.strip()
        S = "".join(y for y in R.values() if len(y) == K); h = np.empty(0, np.uint64)
        for i in range(0, len(S), K * 20000): u = S[i:i + K * 20000]; h = np.concatenate((h, H(u)[::K]))
        j = np.minimum(np.searchsorted(s.u, h), len(s.u) - 1); ok = s.u[j] == h; own = np.isin(h, np.unique(np.concatenate([H(O[a]) for a in z.P[q]["tr"]]))); a, b = (cover(s, j[ok & m], len(z.nd)) for m in (own, ~own)); f = lambda y: float((sh_ * np.minimum(y[E] / x[E], 1)).sum()); A, B = f(a), f(b)
        o.append((t, p, r, q, len(E), f"{A:.3f}", f"{B:.3f}", f"{max(0., 1 - A - B):.3f}", len(R), f"{own.mean():.3f}", f"{(ok & ~own).mean():.3f}", f"{(~ok & ~own).mean():.3f}"))
    return o
if __name__ == "__main__":
    t0 = time.time(); pg = sys.argv[3].split(","); J = collections.defaultdict(set); NH = collections.Counter(); C = ("bases_in_the_own_sequences", "only_in_other_panel_sequences", "in_none_of_them")
    for x in csv.DictReader(open("hap.classes.tsv"), delimiter="\t"):
        if x["program"] in pg and x["test"] in os.environ.get("TESTS", " ".join(SIX)).split() and x["class"].startswith(("extra", "missing", "the magnet wins")): J[x["test"], x["program"], x["region"]].add(x["person"]); NH[x["test"], x["program"], x["region"], x["person"], x["class"]] += 1
    A = sorted(((*k, sorted(v)) for k, v in J.items()), key=lambda a: int(a[2].split("_")[1]) - int(a[2].split("_")[2])); O = []; print("people x regions", sum(len(a[3]) for a in A), "regions", len(A), flush=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as e:
        for i, o in enumerate(e.map(job, A)): O += o; print(i + 1, "of", len(A), "regions", round(time.time() - t0), "s", flush=True) if i % 50 == 49 else None
    F = open(sys.argv[2] + ".tsv", "w"); print("test", "program", "region", "person", "extra_nodes", *C, "reads_of_the_region", *["all_" + c for c in C], sep="\t", file=F); [print(*y, sep="\t", file=F) for y in O]
    X = {y[:4]: y for y in O}; N = collections.Counter(); D = collections.defaultdict(list); why = lambda y: "no extra node pushes the magnet" if not y[4] else ("the person's own bases", "bases of another panel sequence", "reads that differ from every panel sequence")[int(np.argmax([float(u) for u in y[5:8]]))]
    for (*k, cl), n in NH.items(): y = X[tuple(k)]; u = why(y); D[k[1], k[0]].append(y); D[k[1], "all"].append(y); N[k[1], k[0], cl, u] += n; N[k[1], "all", cl, u] += n
    f = open(sys.argv[2] + ".classes.tsv", "w"); print("program", "test", "class", "most_of_the_extra_reads", "wrong_haplotypes", sep="\t", file=f); [print(*k, n, sep="\t", file=f) for k, n in sorted(N.items())]; [print(k[0], k[2], k[3], n, sep="\t") for k, n in sorted(N.items()) if k[1] == "all"]
    for k, L in sorted(D.items()): L = [y for y in L if y[4]]; m = lambda i: f"{st.median(float(y[i]) for y in L):.2f}"; print(*k, "| people x regions with extra nodes", len(L), *([f"| median share on the extra nodes and in all reads of the region: own bases {m(5)} and {m(9)}, only another panel sequence {m(6)} and {m(10)}, in no panel sequence {m(7)} and {m(11)}"] if L else []))
    print("done", round(time.time() - t0), "s")
