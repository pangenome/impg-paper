#!/usr/bin/env python3
# Case regions: sample coverage (43-case-cos.sh pack) on core, GRCh38-lacking and loop nodes, and the rank of the true pair in a cos table. Usage: 52-graph-coverage.py GFA PACK COS SAMPLE
# sample coverage (pack count, length-normalized) on nodes the true haplotypes have and grch38 lacks, vs nodes every path has once
import sys, collections, statistics
gfa, pack, cos, sample = sys.argv[1:5]
seg, paths = {}, {}
for l in open(gfa):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'S': seg[f[1]] = len(f[2])
    elif f[0] == 'P': paths[f[1]] = collections.Counter(s[:-1] for s in f[2].split(','))
cov = {l.split('\t')[0]: float(l.split('\t')[1]) for l in open(pack) if not l.startswith('#')}
g = next(p for p in paths if p.startswith('grch38')); tr = [p for p in paths if p.startswith(sample + '#')]
core = [n for n in seg if all(c[n] == 1 for c in paths.values())]
lack = [n for n in seg if paths[g][n] < min(paths[t][n] for t in tr)]
loopn = [n for n in seg if max(c[n] for c in paths.values()) > 1]
w = lambda ns: sum(cov.get(n, 0) * seg[n] for n in ns) / max(1, sum(seg[n] for n in ns))
rank = {}
for l in open(cos):
    if l.startswith('#'): continue
    x = l.split('\t'); ps = x[8].split(',')
    if all(p in tr for p in ps) and len(set(ps)) == 2 and 'true' not in rank: rank['true'] = (int(x[0]), float(x[3]))
    if 'top' not in rank: rank['top'] = (1, float(x[3]), x[8])
print(f"{gfa.split('/')[0]:6} core nodes {len(core)} ({sum(seg[n] for n in core)} bp) cov {w(core):.2f} | true haps have, grch38 lacks: {len(lack)} nodes {sum(seg[n] for n in lack)} bp cov {w(lack):.2f} | loop nodes {sum(seg[n] for n in loopn)} bp cov {w(loopn):.2f} | true pair rank {rank['true'][0]} cos {rank['true'][1]:.4f}, top cos {rank['top'][1]:.4f}")
