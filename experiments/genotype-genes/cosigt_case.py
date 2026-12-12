#!/usr/bin/env python3
"""The vectors behind one COSIGT call: path node-count matrix (odgi paths -H), sample coverage (gafpack), node mask.
Recomputes COSIGT's cosine (cmd/cosigt/main.go: sum of the path vectors of a pair against the sample vector, masked nodes
skipped, no weights) for every pair, and prints per path its length, node visits and largest per-node count, and the
nodes with the most sample coverage with their count on every path.
Usage: cosigt_case.py PATHS.tsv.gz COV.gz MASK.tsv NODE_LENGTH.tsv"""
import gzip, itertools, math, sys

paths_f, cov_f, mask_f, len_f = sys.argv[1:]
with gzip.open(paths_f, 'rt') as f:
    nodes = f.readline().rstrip('\n').split('\t')[1:]
    P = {l.split('\t')[0]: [float(x) for x in l.rstrip('\n').split('\t')[1:]] for l in f}
with gzip.open(cov_f, 'rt') as f:
    rows = [l.rstrip('\n').split('\t') for l in f if l.strip()]
hdr = [r for r in rows if r[1] == 'node.1']
val = [r for r in rows if r[1] != 'node.1']
if len(hdr) != 1 or len(val) != 1 or hdr[0][1:] != nodes:
    sys.exit(f'unexpected gafpack table: {len(hdr)} header rows, {len(val)} value rows, node names equal {hdr and hdr[0][1:] == nodes}')
B = [float(x) for x in val[0][1:]]
mask = [l.strip() == '1' for l in open(mask_f)]
if len(mask) != len(nodes):
    sys.exit(f'mask has {len(mask)} rows, graph has {len(nodes)} nodes')
L = dict(l.split() for l in open(len_f))
ln = [int(L[n]) for n in nodes]


def cos(a):
    d = sum(x * y for x, y, m in zip(a, B, mask) if m)
    na = sum(x * x for x, m in zip(a, mask) if m)
    nb = sum(y * y for y, m in zip(B, mask) if m)
    return d / math.sqrt(na * nb) if na * nb > 0 else 0.0


print(f'nodes {len(nodes)}, masked out {mask.count(False)}, graph bp {sum(ln)}, sample coverage sum {sum(B):.2f}, squared norm {sum(b * b for b in B):.2f}')
print('path\tbp\tnode_visits\tdistinct_nodes\tmax_count_node\tmax_count\tcoverage_on_path_nodes\tcoverage_off_path_nodes\tcosine_single')
for p, v in P.items():
    on = sum(b for b, x in zip(B, v) if x > 0)
    i = max(range(len(v)), key=lambda k: v[k])
    print(f'{p}\t{int(sum(x * l for x, l in zip(v, ln)))}\t{int(sum(v))}\t{sum(1 for x in v if x > 0)}\t{nodes[i]}\t{int(v[i])}\t{on:.2f}\t{sum(B) - on:.2f}\t{cos(v):.4f}')
print('pair\tcosine')
for a, b in sorted(itertools.combinations_with_replacement(P, 2), key=lambda ab: -cos([x + y for x, y in zip(P[ab[0]], P[ab[1]])])):
    print(f'{a} + {b}\t{cos([x + y for x, y in zip(P[a], P[b])]):.4f}')
print('top 15 nodes by sample coverage: node, bp, coverage, squared share of the sample norm, count per path (' + ', '.join(P) + ')')
nb = sum(b * b for b in B)
for k in sorted(range(len(nodes)), key=lambda k: -B[k])[:15]:
    print(f'{nodes[k]}\t{ln[k]}\t{B[k]:.2f}\t{B[k] * B[k] / nb:.3f}\t' + ' '.join(str(int(v[k])) for v in P.values()))
