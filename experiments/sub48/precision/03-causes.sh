#!/usr/bin/env bash
# What the projected bases without a direct alignment to their tile are: each run of at least 100 bp (set none, depth 3) against the S288C#0 Ty genes with 2 kb flanks (ty.bed), and its length.
# Usage: 03-causes.sh sub43|sub48   (octopus node, after 01-align.sh)
set -euo pipefail
SUB=$1; D=$(cd "$(dirname "$0")" && pwd); I=/moosefs/guarracino/tmp/impg-paper/$SUB-y3; W=/scratch/guarracino/tmp/impg-paper/precision/$SUB
MM2=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2
cd $W; python3 -I - $I $I/input/$SUB.fa $D/ty.bed <<'P'
import sys, collections
I, fa, ty = sys.argv[1:]; D = collections.defaultdict
fai = {f[0]: tuple(map(int, f[1:5])) for f in (l.split("\t") for l in open(fa + ".fai"))}; fh = open(fa, "rb")
def seq(n, a, b):
    L, off, lb, lw = fai[n]; a, b = max(0, a), min(L, b); x, y = off + a // lb * lw + a % lb, off + b // lb * lw + b % lb
    fh.seek(x); return fh.read(y - x).replace(b"\n", b"").decode()
ix = {"%s:%s-%s" % tuple(l.split()[:3]): i for i, l in enumerate(open(f"{I}/none/tiles.bed"))}
def union(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
q, h = D(list), D(list)
for l in open(f"{I}/none/tiles.x.m3.bed"):
    c, a, b, n = l.split("\t")[:4]
    if not c.startswith("S288C#0#"): q[ix[n], c].append((int(a), int(b)))
for l in open("tile.paf"):
    f = l.split("\t"); t, c, s = f[0].split("|"); h[int(t), c].append((int(s) + int(f[2]), int(s) + int(f[3])))
with open("unaligned.fa", "w") as o:
    for k, v in q.items():
        for a, b in union(v):
            p = a
            for x, y in union(h.get(k, [])) + [[b, b]]:
                x, y = min(max(x, p), b), min(max(y, p), b)
                if x - p >= 100: o.write(f">{k[0]}|{k[1]}|{p}|{x}\n{seq(k[1], p, x)}\n")
                p = max(p, y)
with open("ty.fa", "w") as o:
    for l in open(ty):
        c, a, b, n = l.split()[:4]; o.write(f">{n}\n{seq(c, int(a) - 2000, int(b) + 2000)}\n")
P
$MM2 -x asm20 -k 13 -w 5 -P -c -t 40 ty.fa unaligned.fa 2> ty.err | cut -f1-12 > ty.paf
python3 -I - <<'P'
import collections
L = {l[1:].strip(): int(l.split("|")[3]) - int(l.split("|")[2]) for l in open("unaligned.fa") if l[0] == ">"}
h = collections.defaultdict(list)
for l in open("ty.paf"): f = l.split("\t"); h[f[0]].append((int(f[2]), int(f[3])))
t = 0; full = 0
for k, v in h.items():
    e = c = 0
    for a, b in sorted(v): c += max(0, b - max(a, e)); e = max(e, b)
    t += c; full += 2 * c >= L[k]
B = sum(L.values()); print(f"runs {len(L)} bp {B}; aligned to Ty {t} bp ({t / B:.4f}), runs at least half Ty {full}")
for lo, hi in ((100, 1000), (1000, 5000), (5000, 7000), (7000, 20000), (20000, 10**9)):
    x = [v for v in L.values() if lo <= v < hi]; print(f"length {lo} to {hi}: runs {len(x)} bp {sum(x)}")
for k in sorted((k for k in L if k not in h), key=lambda k: -L[k])[:5]: print("longest not Ty", k, L[k])
for k in sorted((k for k in L if k in h and 5000 < L[k] < 7000))[:2]: print("example Ty", k, L[k])
P
