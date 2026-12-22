"""Where the projected bp without a direct alignment come from: per set and depth, end tiles (within 30 kb of an S288C#0 chromosome end) against the other tiles, and the tiles that hold most of them.
Usage: python3 -I 04-where.py Y3_DIR FASTA W"""
import sys, collections
I, fa, W = sys.argv[1:]; D = collections.defaultdict
L = {f[0]: int(f[1]) for f in (l.split("\t") for l in open(fa + ".fai"))}
def union(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
def inter(u, v):
    t, j = 0, 0
    for a, b in u:
        while j < len(v) and v[j][1] <= a: j += 1
        i = j
        while i < len(v) and v[i][0] < b: t += min(b, v[i][1]) - max(a, v[i][0]); i += 1
    return t
tiles = [l.split()[:3] for l in open(f"{I}/none/tiles.bed")]; ix = {f"{c}:{a}-{b}": i for i, (c, a, b) in enumerate(tiles)}
end = {i: int(a) < 30000 or int(b) > L[c] - 30000 for i, (c, a, b) in enumerate(tiles)}
H = D(list)
for l in open(f"{W}/tile.paf"):
    f = l.split("\t"); t, c, s = f[0].split("|"); H[int(t), c].append((int(s) + int(f[2]), int(s) + int(f[3])))
H = {k: union(v) for k, v in H.items()}
print("set\tmax_depth\ttiles\tn_tiles\tprojected_bp\tprecision\tunaligned_bp\tunaligned_share")
for s in ("none", "giant_0.99", "tree_5_2_0.05"):
    for m in (1, 2, 3):
        d = D(list)
        for l in open(f"{I}/{s}/tiles.x.m{m}.bed"):
            c, a, b, n = l.split("\t")[:4]
            if not c.startswith("S288C#0#"): d[ix[n], c].append((int(a), int(b)))
        P, Q, bad = D(int), D(int), D(int)
        for k, v in d.items():
            u = union(v); q = sum(b - a for a, b in u); x = inter(u, H.get(k, [])); g = "end" if end[k[0]] else "inner"
            P[g] += q; Q[g] += x; bad[k[0]] += q - x
        T = sum(bad.values())
        for g in ("end", "inner"): print(s, m, g, sum(end[i] == (g == "end") for i in range(len(tiles))), P[g], f"{Q[g] / P[g]:.4f}", P[g] - Q[g], f"{(P[g] - Q[g]) / T:.4f}", sep="\t")
        if s == "none" and m == 3:
            top = sorted(bad, key=lambda i: -bad[i]); print("top tiles: " + ", ".join(f"{':'.join(tiles[i][:2])} {bad[i] / 1e6:.2f} Mb" for i in top[:12]), file=sys.stderr)
            print(f"tiles holding half of the unaligned bp: {next(n for n in range(1, 129) if sum(bad[i] for i in top[:n]) >= T / 2)}", file=sys.stderr)
