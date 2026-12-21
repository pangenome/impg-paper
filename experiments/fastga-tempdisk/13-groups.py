#!/usr/bin/env python3
"""Groups of haplotypes by Mash distance (mashdist TSV), without species labels: the threshold is the geometric mean of
the two distances on either side of the largest gap in log10(distance) over all haplotype pairs; groups are the connected
components of the pairs below it (single linkage). Species labels are only read to check the groups.
Writes OUT.gaps.tsv (the 5 largest gaps), OUT.hist.tsv (pairs per log10 bin, by same or different species),
OUT.groups.tsv (group, haplotypes, species counts) and OUT.threshold (one number). Usage: 13-groups.py MASH.tsv SPECIES.tsv OUT"""
import collections, math, sys, time
mf, spf, out = sys.argv[1:4]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] groups {mf}: {m}", file=sys.stderr, flush=True)
sp = dict(l.rstrip('\n').split('\t') for l in open(spf) if l.strip())
rows = [l.rstrip('\n').split('\t') for l in open(mf)][1:]
pairs = [(a, b, float(d)) for a, b, _, d in rows]
haps = sorted({h for a, b, _ in pairs for h in (a, b)})
missing = [h for h in haps if h not in sp]
if missing: sys.exit(f'groups: {len(missing)} haplotypes without species, e.g. {missing[:3]}')
zero = [p for p in pairs if p[2] <= 0]
if zero: sys.exit(f'groups: {len(zero)} pairs at distance 0 (log scale undefined), e.g. {zero[:3]}')
ds = sorted({d for _, _, d in pairs})
gaps = sorted(((math.log10(ds[i + 1]) - math.log10(ds[i]), ds[i], ds[i + 1]) for i in range(len(ds) - 1)), reverse=True)
thr = math.sqrt(gaps[0][1] * gaps[0][2])
log(f'{len(haps)} haplotypes, {len(pairs)} pairs, distance {ds[0]} to {ds[-1]}; largest log10 gap {gaps[0][0]:.3f} between {gaps[0][1]} and {gaps[0][2]}, threshold {thr:.6f}')
with open(f'{out}.gaps.tsv', 'w') as o:
    print('rank\tlog10_gap\tbelow\tabove\tpairs_below\tpairs_above', file=o)
    for r, (g, lo, hi) in enumerate(gaps[:5], 1):
        print(f'{r}\t{g:.4f}\t{lo}\t{hi}\t{sum(d <= lo for *_, d in pairs)}\t{sum(d >= hi for *_, d in pairs)}', file=o)
H = collections.Counter()
for a, b, d in pairs: H[(math.floor(math.log10(d) * 10) / 10, sp[a] == sp[b])] += 1
with open(f'{out}.hist.tsv', 'w') as o:
    print('log10_bin_start\tdistance_bin_start\tsame_species_pairs\tdifferent_species_pairs', file=o)
    for b in sorted({k[0] for k in H}): print(f'{b:.1f}\t{10 ** b:.5f}\t{H[(b, True)]}\t{H[(b, False)]}', file=o)
par = {h: h for h in haps}
def find(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for a, b, d in pairs:
    if d < thr: par[find(a)] = find(b)
G = collections.defaultdict(list)
for h in haps: G[find(h)].append(h)
groups = sorted(G.values(), key=lambda g: (-len(g), g[0]))
same_sp = [(a, b, d) for a, b, d in pairs if sp[a] == sp[b]]; diff_sp = [(a, b, d) for a, b, d in pairs if sp[a] != sp[b]]
log(f'same-species pairs {len(same_sp)}: max distance {max(d for *_, d in same_sp)}; different-species pairs {len(diff_sp)}: min distance {min(d for *_, d in diff_sp)}')
with open(f'{out}.groups.tsv', 'w') as o:
    print('group\tsize\tspecies\thaplotypes', file=o)
    for i, g in enumerate(groups, 1):
        c = collections.Counter(sp[h] for h in g)
        print(f'g{i}\t{len(g)}\t' + ','.join(f'{s.split()[-1]}:{n}' for s, n in c.most_common()) + '\t' + ','.join(g), file=o)
        log(f'g{i}: {len(g)} haplotypes, {dict(c)}')
open(f'{out}.threshold', 'w').write(f'{thr:.6f}\n')
