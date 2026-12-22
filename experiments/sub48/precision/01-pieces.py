"""Union per tile and target sequence of the intervals of all sets and depths, S288C#0 excluded: q.N.fa (tile N), t.N.fa, pieces.tsv (tile, sequence, start, end).
Usage: python3 -I 01-pieces.py Y3_DIR FASTA OUT_DIR"""
import sys, collections
I, fa, W = sys.argv[1:]
fai = {f[0]: tuple(map(int, f[1:5])) for f in (l.split("\t") for l in open(fa + ".fai"))}
fh = open(fa, "rb")
def seq(n, a, b):
    _, off, lb, lw = fai[n]; x, y = off + a // lb * lw + a % lb, off + b // lb * lw + b % lb
    fh.seek(x); return fh.read(y - x).replace(b"\n", b"").decode()
tiles = [l.split()[:3] for l in open(f"{I}/none/tiles.bed")]
ix = {f"{c}:{a}-{b}": i for i, (c, a, b) in enumerate(tiles)}
iv = collections.defaultdict(list); rows = 0
for s in ("none", "giant_0.99", "tree_5_2_0.05"):
    for m in (1, 2, 3):
        for l in open(f"{I}/{s}/tiles.x.m{m}.bed"):
            c, a, b, n = l.split("\t")[:4]; rows += 1
            if not c.startswith("S288C#0#"): iv[ix[n], c].append((int(a), int(b)))
out = open(f"{W}/pieces.tsv", "w"); q = [open(f"{W}/fa/q.{i}.fa", "w") for i in range(len(tiles))]; n = bp = 0
for (i, c), v in sorted(iv.items()):
    u = []
    for a, b in sorted(v):
        if u and a <= u[-1][1]: u[-1][1] = max(u[-1][1], b)
        else: u.append([a, b])
    for a, b in u:
        x = seq(c, a, b); assert len(x) == b - a, (c, a, b)
        q[i].write(f">{i}|{c}|{a}\n{x}\n"); out.write(f"{i}\t{c}\t{a}\t{b}\n"); n += 1; bp += b - a
for i, (c, a, b) in enumerate(tiles): open(f"{W}/fa/t.{i}.fa", "w").write(f">{i}\n{seq(c, int(a), int(b))}\n")
print(f"{len(tiles)} tiles, {rows} rows, {n} pieces, {bp} bp", file=sys.stderr)
