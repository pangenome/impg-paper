# is ideal.py (hash of every 150 bases, no aligner) equal to the real programs on error-free reads (perfect.py, bwa-mem2 + gfainject + gafpack)? Every person of the panel with a file in perfect/: reads per node in copies of the true pair, and who wins
import glob, gzip, sys
from ideal import *
if __name__ == "__main__":
    D = collections.defaultdict(list)
    for f in sorted(glob.glob("perfect/*/*/*/*.gz")):
        _, p, t, r, q = f[:-3].split("/")
        if t not in PANEL and ".gaf" not in q: D[t, p, r].append((q, f))
    n = collections.Counter(); W = []
    for (t, p, r), L in D.items():
        z = CaseG(t, p, r, {q for q, _ in L}); s = Spell(z); O = seqs(RD[t], r.split("_")[0], r)
        for q, f in L:
            v = z.P[q]; a, _ = s.reads([O[k] for k in v["tr"]]); h = dict(zip(*[l.rstrip("\n").split("\t")[1:] for l in gzip.open(f, "rt")][:2])); b = np.array([float(h[k if k in h else "node." + k]) for k in z.nd]); a, b = a / z.expected({**v, "x": a})[2], b / z.expected({**v, "x": b})[2]; win = [bool(C[tuple(v["rf"])] >= C[tuple(v["cl"])] - 1e-12) for C in (z.score(a), z.score(b))]; k = (z.M[v["rf"][0]] + z.M[v["rf"][1]] + a + b) > 0
            W.append((np.corrcoef(a[k], b[k])[0, 1], float((abs(a[k] - b[k]) < .2).mean()))); n["people x regions"] += 1; n["same winner between the true and the called pair"] += win[0] == win[1]; n["same right or wrong call"] += z.right(a, v)[0] == z.right(b, v)[0]; n[p] += 1
    print(dict(n), "| correlation of the reads per node: median", round(float(np.median([w[0] for w in W])), 4), "lowest", round(min(w[0] for w in W), 4), "| nodes within 0.2 copies: median", round(float(np.median([w[1] for w in W])), 4), "lowest", round(min(w[1] for w in W), 4))
