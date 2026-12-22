"""Per set and transitive depth: share of the projected bp (merged per tile and sequence, S288C#0 excluded) that minimap2 aligns directly to the same tile (precision), the same against the
control tile, the bp new at this depth, and intervals with less than half of their bp aligned. All, and per species when the FASTA has more than one.
Usage: python3 -I 02-score.py Y3_DIR SPECIES W > precision.tsv"""
import sys, collections
I, species, W = sys.argv[1:]; D = collections.defaultdict
sp = dict(l.rstrip("\n").split("\t")[:2] for l in open(species))
def union(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
size = lambda u: sum(b - a for a, b in u)
def inter(u, v):
    o, j = [], 0
    for a, b in u:
        while j < len(v) and v[j][1] <= a: j += 1
        i = j
        while i < len(v) and v[i][0] < b: o.append([max(a, v[i][0]), min(b, v[i][1])]); i += 1
    return o
def hits(p):
    d = D(list)
    for l in open(p):
        f = l.split("\t"); t, c, s = f[0].split("|"); d[int(t), c].append((int(s) + int(f[2]), int(s) + int(f[3])))
    return {k: union(v) for k, v in d.items()}
H, C = hits(f"{W}/tile.paf"), hits(f"{W}/control.paf")
tiles = [l.split()[:3] for l in open(f"{I}/none/tiles.bed")]; ix = {f"{c}:{a}-{b}": i for i, (c, a, b) in enumerate(tiles)}
print("set\tmax_depth\tspecies\tprojected_bp\taligned_bp\tprecision\tcontrol\tnew_bp\tnew_aligned_bp\tnew_precision\tintervals\tintervals_below_half")
many = len({sp[k] for k in sp}) > 1
for s in ("none", "giant_0.99", "tree_5_2_0.05"):
    prev = {}
    for m in (1, 2, 3):
        d = D(list)
        for l in open(f"{I}/{s}/tiles.x.m{m}.bed"):
            c, a, b, n = l.split("\t")[:4]
            if not c.startswith("S288C#0#"): d[ix[n], c].append((int(a), int(b)))
        A = D(lambda: [0] * 7)
        for k, v in d.items():
            u, h = union(v), H.get(k, []); p = prev.get(k, []); x = inter(u, h)
            old, oldx = size(inter(u, p)), size(inter(x, p))
            r = [size(u), size(x), size(inter(u, C.get(k, []))), size(u) - old, size(x) - oldx, len(u), sum(2 * size(inter([q], h)) < q[1] - q[0] for q in u)]
            for g in ["all"] + ([sp["#".join(k[1].split("#")[:2])]] if many else []):
                for i, y in enumerate(r): A[g][i] += y
        for g in sorted(A, key=lambda g: (g != "all", g)):
            q, y, c, n, z, w, lo = A[g]; print(s, m, g, q, y, f"{y / q:.4f}", f"{c / q:.4f}", n, z, f"{z / n:.4f}" if n else "NA", w, lo, sep="\t")
        prev = {k: union(v) for k, v in d.items()}
