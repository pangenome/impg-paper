#!/usr/bin/env python3
"""make NAME WINDOWS MISSING: 8 random haplotypes that differ from a random reference at 2% of the bases, their alignments, and windows of 1 kb.
With MISSING 1 haplotype h0 has no alignment in every second window. check PCA.tsv: the rule of impg by haplotype name. The haplotype with the
largest coordinate of an axis in most of the 3 previous windows must keep its sign in the next window. Ties, also of two haplotypes with the same largest coordinate, and coordinates of 0 are left out.
runs DIR NAME...: the outputs DIR/NAME.*.tsv of identical runs, the axes with another sign and those with another value."""
import collections, glob, random, sys
def make(name, windows, missing):
    random.seed(3); B = "ACGT"; n = 1000 * windows; ref = "".join(random.choice(B) for _ in range(n)); fa, paf = open(f"{name}.fa", "w"), open(f"{name}.paf", "w"); print(f">ref#0#chr1\n{ref}", file=fa)
    for h in range(8):
        s = "".join(B[(B.index(c) + 1 + random.randrange(3)) % 4] if random.random() < .02 else c for c in ref); print(f">h{h}#0#chr1\n{s}", file=fa)
        for a, b in [(a, a + 1000) for a in range(0, n, 2000)] if missing and h == 0 else [(0, n)]:
            print(f"h{h}#0#chr1", n, a, b, "+", "ref#0#chr1", n, a, b, 0, 0, 60, "cg:Z:" + "".join("1=" if x == y else "1X" for x, y in zip(s[a:b], ref[a:b])), sep="\t", file=paf)
    with open(f"{name}.bed", "w") as f:
        for a in range(0, n, 1000): print("ref#0#chr1", a, a + 1000, f"w{a // 1000}", sep="\t", file=f)
def check(path):
    P = collections.defaultdict(lambda: collections.defaultdict(dict)); n = bad = 0
    with open(path) as f:
        next(f)
        for l in f: v = l.split("\t"); P[int(v[1])][int(v[4])][v[3]] = float(v[5])
    W = sorted(P); top = lambda w, k: max(P[w][k], key=lambda h: abs(P[w][k][h])); tie = lambda w, k: (lambda x: len(x) > 1 and x[0] - x[1] < 1e-6)(sorted(map(abs, P[w][k].values()), reverse=True))
    for i in range(1, len(W)):
        for k in P[W[i]]:
            prev = [(top(w, k), P[w][k][top(w, k)] > 0) for w in W[max(0, i - 3):i]]; c = collections.Counter(h for h, _ in prev).most_common()
            s = [x for h, x in prev if h == c[0][0]]
            if any(tie(w, k) for w in W[max(0, i - 3):i]): continue
            if (len(c) > 1 and c[0][1] == c[1][1]) or 2 * sum(s) == len(s) or abs(P[W[i]][k].get(c[0][0], 0)) < 1e-6: continue
            n += 1; bad += (P[W[i]][k][c[0][0]] > 0) != (2 * sum(s) > len(s))
    print("sign_rule_" + path.split(".")[0], len(W), n, bad, "n axes with one haplotype that sets the sign, and how many change sign", sep="\t")
def runs(d, names):
    print("polarization", "windows", "axes", "runs", "different_outputs", "axes_with_another_sign_in_a_run", "axes_with_another_value_in_a_run", sep="\t")
    for n in names:
        T = []
        for p in sorted(glob.glob(f"{d}/{n}.*.tsv")):
            P = collections.defaultdict(dict); T.append(P)
            for l in open(p).read().splitlines()[1:]: v = l.split("\t"); P[v[0], v[1], v[4]][v[3]] = float(v[5])
        same = lambda x, y, s: x.keys() == y.keys() and all(abs(x[g] - s * y[g]) < 2e-6 for g in x); flip = {a for t in T for a in T[0] if not same(T[0][a], t[a], 1)}; other = {a for t in T for a in flip if not same(T[0][a], t[a], 1) and not same(T[0][a], t[a], -1)}
        print(n, len({a[:2] for a in T[0]}), len(T[0]), len(T), len({repr(sorted((a, sorted(x.items())) for a, x in t.items())) for t in T}), len(flip - other), len(other), sep="\t")
if sys.argv[1] == "runs": runs(sys.argv[2], sys.argv[3:])
elif sys.argv[1] == "make": make(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
else: check(sys.argv[2])
