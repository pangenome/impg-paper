"""Scores the SYNG graphs of 01-graphs.sh against direct alignments of their own paths, one row per region and min-run.
Every path is aligned to the path of the queried region (reference) with minimap2 -x asm20 -c --eqx. A graph pair is a base of a path and a base of the reference on the same node base.
precision: graph pairs that are matches of any minimap2 chain (-P). recall: matches of the primary chains that are graph pairs. Also nodes, graph bp, path bp.
Usage: python3 -I 02-score.py GRAPH_DIR REGIONS_BED THREADS MINIMAP2 > scores.tsv   (REGIONS_BED: contig, start, end, name)"""
import sys, re, os, subprocess, tempfile, collections
from multiprocessing import Pool
G, bed, T, MM = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]; D = collections.defaultdict
R = ("r3", "r4", "r5"); comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def union(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
def size(d): return sum(b - a for v in d.values() for a, b in v)
def common(x, y):
    t = 0
    for k, u in x.items():
        v = y.get(k)
        if not v: continue
        i = j = 0
        while i < len(u) and j < len(v):
            t += max(0, min(u[i][1], v[j][1]) - max(u[i][0], v[j][0]))
            if u[i][1] < v[j][1]: i += 1
            else: j += 1
    return t
def gfa(p):
    s, P = {}, {}
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        if f[0] == "S": s[f[1]] = f[2]
        elif f[0] == "P": assert f[1] not in P, (p, f[1]); P[f[1]] = [(x[:-1], x[-1]) for x in f[2].split(",")]
    return s, P
def spell(s, w): return "".join(s[n] if o == "+" else s[n][::-1].translate(comp) for n, o in w)
def pairs(s, P, ref):
    at, p, out = D(list), 0, D(list)
    for n, o in P[ref]: at[n].append((p, o)); p += len(s[n])
    for name, w in P.items():
        if name == ref: continue
        q = 0
        for n, o in w:
            L = len(s[n])
            for r, ro in at.get(n, ()): out[(name, "+", r - q) if o == ro else (name, "-", r + L - 1 + q)].append((q, q + L))
            q += L
    return {k: union(v) for k, v in out.items()}
def align(fa, rf, opt):
    out = D(list)
    r = subprocess.run([MM, "-x", "asm20", "-c", "--eqx", "-t", "1", *opt, rf, fa], capture_output=True, text=True, check=True)
    for l in r.stdout.splitlines():
        f = l.split("\t"); qs, qe, rs = int(f[2]), int(f[3]), int(f[7]); st = f[4]
        cg = next(x[5:] for x in f[12:] if x.startswith("cg:Z:")); q = qs if st == "+" else qe
        for n, c in re.findall(r"(\d+)([=XID])", cg):
            n = int(n)
            if c == "=":
                if st == "+": out[f[0], "+", rs - q].append((q, q + n))
                else: out[f[0], "-", rs + q - 1].append((q - n, q))
            if c != "I": rs += n
            if c != "D": q += n if st == "+" else -n
    return {k: union(v) for k, v in out.items()}
def one(a):
    c, b, e, name = a; b, e = int(b), int(e); fs = [f"{G}/{r}/{re.sub('[^A-Za-z0-9._-]', '_', name)}.gfa" for r in R]
    g = [gfa(f) for f in fs]; seqs = {n: spell(g[0][0], w) for n, w in g[0][1].items()}
    for s, P in g[1:]: assert {n: spell(s, w) for n, w in P.items()} == seqs, ("paths differ", name)
    inside = []
    for n in seqs:
        m = re.fullmatch(r"(.+):(\d+)-(\d+)", n)
        if m[1] == c: inside.append((min(e, int(m[3])) - max(b, int(m[2])), n))
    ref = max(inside)[1]
    with tempfile.TemporaryDirectory() as t:
        open(f"{t}/r.fa", "w").write(f">r\n{seqs[ref]}\n"); open(f"{t}/q.fa", "w").write("".join(f">{n}\n{x}\n" for n, x in seqs.items() if n != ref))
        every, prim = align(f"{t}/q.fa", f"{t}/r.fa", ["-P"]), align(f"{t}/q.fa", f"{t}/r.fa", ["--secondary=no"])
    o = []
    for r, (s, P) in zip(R, g):
        x = pairs(s, P, ref)
        o.append("\t".join(map(str, (name, r, len(P), sum(map(len, seqs.values())), len(s), sum(map(len, s.values())), size(x), common(x, every), size(prim), common(prim, x)))))
    return o
if __name__ == "__main__":
    A = [l.rstrip("\n").split("\t")[:4] for l in open(bed)]
    print("region\tmin_run\tpaths\tpath_bp\tnodes\tgraph_bp\tgraph_pairs\tgraph_pairs_aligned\ttruth_pairs\ttruth_pairs_in_graph")
    with Pool(T) as p:
        for o in p.imap_unordered(one, A): print("\n".join(o), flush=True)
