#!/usr/bin/env python3
"""Test A: every shared column of impg similarity against odgi similarity, pair by pair, on the three graphs of 04-odgi.sh.
other_than_on_impg_graph: pairs whose intersection by odgi differs from the one on impg query -o gfa.
Usage: 06-odgi-compare.py WORKDIR SCRATCH CPUS; writes WORKDIR/tables/a.regions.tsv, a.summary.tsv, a.largest.tsv"""
import collections, heapq, multiprocessing, os, sys, time
W, L, T = sys.argv[1], sys.argv[2], int(sys.argv[3])
log = lambda m: print(time.strftime("[%F %T %Z]"), m, file=sys.stderr, flush=True)
COL = ["intersection", "jaccard.similarity", "cosine.similarity", "dice.similarity", "estimated.identity"]
def table(path):
    t = {}
    with open(path) as f:
        h = f.readline().rstrip("\n").split("\t"); ix = [h.index(c) for c in ("group.a", "group.b", "group.a.length", "group.b.length", *COL)]
        for l in f:
            v = l.rstrip("\n").split("\t"); v = [v[i] for i in ix]; k = (v[0], v[1])
            if k in t: raise SystemExit(f"{path}: {k} twice")
            t[k] = (int(v[2]), int(v[3]), int(v[4]), *map(float, v[5:]))
    for (a, b), v in t.items():
        w = t[b, a]
        if (w[1], w[0], *w[2:]) != v: raise SystemExit(f"{path}: {a} {b} is not symmetric")
    return t
def region(r):
    o = f"{L}/impg/{r}"; rows, big = [], []
    for mode in ("ind", "hap"):
        I = table(f"{o}/{mode}"); copies = collections.Counter("#".join(a.split("#")[:2]) for a, b in table(f"{o}/ind") if a == b)
        many = lambda k: mode == "hap" and max(copies[k[0]], copies[k[1]]) > 1
        T3 = {g: table(f"{o}/{g}.{mode}") for g in ("impg", "raw", "fixed")}
        for g, G in T3.items():
            for cl in ("self", "one", "many"):
                keys = [k for k in I.keys() | G.keys() if (k[0] == k[1] if cl == "self" else k[0] < k[1] and many(k) == (cl == "many"))]
                both = [k for k in keys if k in I and k in G]; d = {k: [I[k][i] - G[k][i] for i in range(7)] for k in both}
                m = lambda i: max((abs(v[i]) for v in d.values()), default=0)
                # the formulas of odgi, recomputed at full precision from its integers, against the seven decimals of impg
                f = lambda k: (lambda a, b, n: (n / (a + b - n), n / (a * b) ** .5, 2 * n / (a + b)))(*G[k][:3])
                form = max((abs(x - y) for k in both if d[k][2] == 0 for x, y in zip(f(k), I[k][3:6])), default=0)
                rows.append([r, mode, g, cl, len(both), len([k for k in keys if k not in G]), len([k for k in keys if k not in I]), sum(v[0] != 0 or v[1] != 0 for v in d.values()),
                             sum(v[2] < 0 for v in d.values()), sum(v[2] > 0 for v in d.values()), sum(G[k][2] != T3["impg"][k][2] for k in both), m(2), m(3), m(4), m(5), m(6), form, max((abs(G[k][6] - G[k][5]) for k in both), default=0), sum(abs(v[3]) for v in d.values()), sum(abs(v[6]) for v in d.values())])
                if d and cl != "self":
                    k = max(sorted(d), key=lambda k: abs(d[k][3])); big.append((abs(d[k][3]), mode, g, cl, r, *k, *map(str, I[k]), *map(str, G[k])))
    return rows, big
regions = [l.split()[3] for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; os.makedirs(f"{W}/tables", exist_ok=True)
H = "region mode graph class pairs only_impg only_odgi length_differs intersection_lower intersection_higher other_than_on_impg_graph max_d_intersection max_d_jaccard max_d_cosine max_d_dice max_d_identity formula_error max_odgi_identity_minus_dice sum_d_jaccard sum_d_identity".split()
with multiprocessing.Pool(T) as p, open(f"{W}/tables/a.regions.tsv", "w") as f:
    print(*H, sep="\t", file=f); S = {}; big = collections.defaultdict(list)
    for n, (rows, b) in enumerate(p.imap(region, regions, 4), 1):
        for r in rows:
            print(*r, sep="\t", file=f); s = S.setdefault(("genes" if r[0] in regions[:5] else "windows", *r[1:4]), [0] * 16)
            for i, v in enumerate(r[4:]): s[i] = max(s[i], v) if H[i + 4].startswith(("max", "formula")) else s[i] + v
        for x in b: big[x[1:4]].append(x)
        if n % 200 == 0: log(f"{n} of {len(regions)} regions")
with open(f"{W}/tables/a.summary.tsv", "w") as f:
    print("regions", *H[1:-2], "mean_d_jaccard", "mean_d_identity", sep="\t", file=f)
    for k, s in S.items():
        if s[0] or s[1] or s[2]: print(*k, *(f"{x:.3g}" if isinstance(x, float) else x for x in s[:14]), *(f"{x / max(s[0], 1):.3g}" for x in s[14:]), sep="\t", file=f)
with open(f"{W}/tables/a.largest.tsv", "w") as f:
    c = ["length_a", "length_b", "intersection", "jaccard", "cosine", "dice", "identity"]
    print("d_jaccard", "mode", "graph", "class", "region", "a", "b", *(f"impg_{x}" for x in c), *(f"odgi_{x}" for x in c), sep="\t", file=f)
    for k in sorted(big):
        for x in heapq.nlargest(5, big[k]): print(f"{x[0]:.7f}", *x[1:], sep="\t", file=f)
log(f"end: {len(regions)} regions")
