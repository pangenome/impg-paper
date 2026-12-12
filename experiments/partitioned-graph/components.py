# Connected components of a GFA (S nodes joined by L lines): count, and the largest sizes in nodes and bp.
import sys
parent = {}; size_bp = {}
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]; x = parent[x]
    return x
links = []
with open(sys.argv[1]) as f:
    for line in f:
        if line[0] == 'S':
            _, n, s = line.split('\t', 3)[:3]; parent[n] = n; size_bp[n] = len(s.rstrip('\n'))
        elif line[0] == 'L':
            p = line.split('\t', 4); links.append((p[1], p[3]))
for a, b in links:
    ra, rb = find(a), find(b)
    if ra != rb: parent[ra] = rb
comp = {}
for n in parent:
    r = find(n); c = comp.setdefault(r, [0, 0]); c[0] += 1; c[1] += size_bp[n]
cs = sorted(comp.values(), key=lambda c: -c[1]); tot = sum(c[1] for c in cs); totn = sum(c[0] for c in cs)
print(f"components {len(cs)} nodes {totn} bp {tot}")
for c in cs[:10]: print(f"nodes {c[0]} ({100*c[0]/totn:.1f}%) bp {c[1]} ({100*c[1]/tot:.1f}%)")
