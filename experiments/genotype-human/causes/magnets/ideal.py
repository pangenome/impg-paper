# FastGA, wfmash, COSIGT, every region with a magnet that is not a tie, all people of the panel, wrong and right: who wins if the reads are perfect? Every 150 bases of the person's own two sequences are one read without errors
# bwa-mem2 -h 10000 and gfainject --alt-hits give such a read to every place of the panel with the same 150 bases, and gafpack --weight-queries divides it among them. We compute this directly with the hash of every 150 bases of the panel, no aligner. Checked against the real programs in perfect.py
# a read counts on other nodes than those of the person when the graph spells the same bases with different nodes in different sequences
# ideal.py JOBS OUT PROGRAMS HAP.tsv -> OUT.tsv (one row per person and region)
import sys, csv, collections, gzip, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
from g2 import *; from goodmat import RD, seqs
K = 150; _g = np.random.default_rng(11); RB = _g.integers(1, 2 ** 64 - 1, 5, dtype=np.uint64); B = int(_g.integers(1, 2 ** 63, dtype=np.uint64)) | 1; BI = pow(B, -1, 2 ** 64); CODE = np.full(256, 4, np.uint8); CODE[[ord(c) for c in "ACGTacgt"]] = [0, 1, 2, 3] * 2; CP = np.array([3, 2, 1, 0, 4], np.uint8)
def powers(b, n): p = np.full(n, np.uint64(b), np.uint64); p[0] = 1; return np.multiply.accumulate(p)
def hashK(a):   # strand-free hash of every window of K bases, modulo 2^64
    n = len(a); p, q = powers(B, n), powers(BI, n); c = lambda x: np.concatenate((np.zeros(1, np.uint64), np.cumsum(x, dtype=np.uint64))); P, Q = c(RB[a] * p), c(RB[CP[a]] * q); return (P[K:] - P[:-K]) * q[:n - K + 1] + (Q[K:] - Q[:-K]) * p[K - 1:]
class Spell:   # the panel sequences as the paths of the graph
    def __init__(s, z):
        t, p, r = z.t, z.prog, z.r; pt = PANEL.get(t, t); gf = (D0 + "why-magnets/svgraphs" if pt == "sv-hgsvc" else MG[pt]) + f"/cosigt/{r}/view/{r}.gfa.gz" if p == "COSIGT" else f"{MG[pt]}/{AL[p]}/{r}/g.gfa"; sq = {}; A = []; st = []; s.L = []; ix = {n.replace("node.", ""): i for i, n in enumerate(z.nd)}
        for l in (gzip.open(gf, "rt") if gf.endswith("gz") else open(gf)):
            f = l.rstrip("\n").split("\t", 3)
            if f[0] == "S": x = CODE[np.frombuffer(f[2].split("\t")[0].encode(), np.uint8)]; sq[f[1]] = (x, CP[x[::-1]])
            elif f[0] == "P": y = [(sq[x[:-1]][x[-1] == "-"], ix[x[:-1]]) for x in f[2].split(",")]; A += [a for a, _ in y]; st += [i for _, i in y]; s.L.append(sum(len(a) for a, _ in y))
        s.st = np.array(st); s.e = np.concatenate(([0], np.cumsum([len(a) for a in A]))); a = np.concatenate(A); s.T = len(a); pid = np.repeat(np.arange(len(s.L)), s.L); s.ok = np.flatnonzero(pid[:s.T - K + 1] == pid[K - 1:]); s.u, s.inv, s.n = np.unique(hashK(a)[s.ok], return_inverse=True, return_counts=True); s.ln = z.ln
    def reads(s, own):   # reads per base of every node, share of the reads without a place in the panel
        h = np.concatenate([hashK(CODE[np.frombuffer(x.encode(), np.uint8)]) for x in own]); j = np.minimum(np.searchsorted(s.u, h), len(s.u) - 1); m = s.u[j] == h; W = np.zeros(s.T + 1); W[s.ok + 1] = (np.bincount(j[m], minlength=len(s.u)) / s.n)[s.inv]; c = np.cumsum(W); cov = c[1:].copy(); cov[K:] -= c[1:-K]; d = np.concatenate(([0.], np.cumsum(cov))); return np.bincount(s.st, d[s.e[1:]] - d[s.e[:-1]], len(s.ln)) / s.ln, 1 - m.mean()
def job(a):
    t, p, r, W = a; z = CaseG(t, p, r); s = Spell(z); O = seqs(RD[t], r.split("_")[0], r); o = []; w = z.w
    for q, v in z.P.items():
        if None in v["rf"] or None in v["cl"] or not (v["bad"] or v["x"] is not None or p != "COSIGT"): continue
        xs, lost = s.reads([O[n] for n in v["tr"]]); x = v["x"]; es, T2, ds = z.expected({**v, "x": xs}); C = z.score(xs)
        if C is None: o.append((t, p, r, q, W.get(q, "wrong elsewhere" if v["bad"] else "right"), "", "", "", *[""] * 9)); continue
        ok, c = z.right(xs, v); y = ["", "", "", "", "", ""]
        if x is not None and v["bad"]: ex, _, dr = z.expected(v); P = z.M[v["cl"][0]] + z.M[v["cl"][1]]; df = (P != T2) & (w > 0); n1, n2 = df & (T2 > P) & (x < .5 * ex), df & (P > T2) & (x > 1.5 * ex + .5 * dr); y = [int(n1.sum()), int((n1 & (xs < .5 * es)).sum()), int(n2.sum()), int((n2 & (xs > 1.5 * es + .5 * ds)).sum()), f"{np.median(xs[n2] / ds):.2f}" if n2.any() else "", f"{np.median(x[n2] / dr):.2f}" if n2.any() and dr else ""]
        vis = z.keep & (T2 > 0); o.append((t, p, r, q, W.get(q, "wrong elsewhere" if v["bad"] else "right"), int(ok), int(C[tuple(v["rf"])] >= C[tuple(v["cl"])] - 1e-12), int(sorted(c) == sorted(v["cl"])), f"{ds:.1f}", f"{lost:.4f}", int(vis.sum()), int((vis & (xs < .5 * es)).sum()), *y))
    return o
if __name__ == "__main__":
    t0 = time.time(); J = collections.defaultdict(dict); pg = sys.argv[3].split(","); only = set(sys.argv[5:])
    for x in csv.DictReader(open(sys.argv[4]), delimiter="\t"):
        if x["program"] in pg and x["test"] not in PANEL and (not only or x["region"] in only): J[x["test"], x["program"], x["region"]][x["person"]] = "tie" if x["class"] == "tie" else "on the magnet"
    A = sorted(((*k, v) for k, v in J.items() if "on the magnet" in v.values()), key=lambda a: int(a[2].split("_")[1]) - int(a[2].split("_")[2])); O = []; print("regions", len(A), flush=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as e:
        for i, o in enumerate(e.map(job, A)): O += o; print(i + 1, "of", len(A), round(time.time() - t0), "s", flush=True) if i % 50 == 49 else None
    F = open(sys.argv[2] + ".tsv", "w"); print("test", "program", "region", "person", "real_call", "right_call_with_ideal_reads", "true_pair_over_called_pair", "same_call", "depth", "reads_without_a_place", "scored_nodes_true_pair", "of_these_short_with_ideal_reads", "short_nodes_real_reads", "short_with_ideal_reads_too", "extra_nodes_real_reads", "extra_with_ideal_reads_too", "median_reads_per_copy_ideal", "median_reads_per_copy_real", sep="\t", file=F); [print(*y, sep="\t", file=F) for y in O]
    for p in pg:
        for t in (*[t for t in SIX if t not in PANEL], "all"):
            v = [y for y in O if y[1] == p and t in (y[0], "all")]
            for k in ("on the magnet", "wrong elsewhere", "tie", "right"):
                u = [y for y in v if y[4] == k and y[5] != ""]; b = [y for y in u if y[12] != ""]
                if u: print(p, t, k, "people x regions", len(u), "| ideal reads: right call", sum(y[5] for y in u), "true pair over the called pair", sum(y[6] for y in u), "same call", sum(y[7] for y in u), "| scored nodes of the true pair", sum(y[10] for y in u), "short with ideal reads", sum(y[11] for y in u), "| short nodes", sum(y[12] for y in b), "short with ideal reads too", sum(y[13] for y in b), "| extra nodes", sum(y[14] for y in b), "extra with ideal reads too", sum(y[15] for y in b))
    print("done", round(time.time() - t0), "s")
