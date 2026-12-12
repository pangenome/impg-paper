#!/usr/bin/env python3
"""Per-window comparison of several tools scored by genotype_score.py (score A) on one region BED and 9 samples.
A sample-region without a row in a tool's windows.tsv is 'no_call'. A tool is right in a region when its status is
both_correct; regions where the truth is absent from the panel (true_haplotype_absent) are counted apart.
Usage: fourway.py REGIONS.bed OUT_PREFIX NAME=WINDOWS.tsv ...
Writes OUT_PREFIX.windows.tsv (one row per sample and region, status and call of every tool), OUT_PREFIX.summary.tsv
(per sample and tool: regions per status, both_correct bp fraction of all region bp) and OUT_PREFIX.patterns.tsv (per
sample, the set of tools that are right: regions, bp, the largest region as example)."""
import collections, sys, time
def log(m): print(f"[{time.strftime('%F %T %Z')}] fourway: {m}", file=sys.stderr, flush=True)
bed, out = sys.argv[1:3]
tools = [a.split('=', 1) for a in sys.argv[3:]]
regions = [(f'S288C#0#{c}:{s}-{e}', int(e) - int(s)) for c, s, e in (l.split('\t')[:3] for l in open(bed) if l.strip())]
rset = {r for r, _ in regions}
samples = ['sim.2', 'sim.5', 'sim.10', 'sim.30', 'sra.AIS', 'pos.AIS.10', 'pos.AIS.30', 'pos.S288C.10', 'pos.S288C.30']
st = {}
for name, f in tools:
    n = extra = 0
    for l in open(f):
        x = l.rstrip('\n').split('\t')
        if x[0] == 'sample': continue
        if x[2] not in rset: extra += 1; continue
        if (name, x[0], x[2]) in st: raise SystemExit(f'{name}: two rows for {x[0]} {x[2]}')
        st[(name, x[0], x[2])] = (x[4], f'{x[5]}/{x[6]}'); n += 1
    log(f'{name}: {n} sample-regions from {f}, {extra} rows outside the BED ignored')
names = [n for n, _ in tools]
summ = collections.defaultdict(collections.Counter); sbp = collections.Counter(); pat = collections.defaultdict(lambda: [0, 0, None])
with open(f'{out}.windows.tsv', 'w') as o:
    o.write('sample\tregion\tregion_bp\t' + '\t'.join(f'{n}_status\t{n}_call' for n in names) + '\tright\n')
    for s in samples:
        for r, bp in regions:
            v = [st.get((n, s, r), ('no_call', '-')) for n in names]
            for n, (a, _) in zip(names, v):
                summ[(s, n)][a] += 1
                if a == 'both_correct': sbp[(s, n)] += bp
            right = '+'.join(n for n, (a, _) in zip(names, v) if a == 'both_correct') or 'none'
            if any(a == 'true_haplotype_absent' for a, _ in v): right = 'truth_absent'
            g = pat[(s, right)]; g[0] += 1; g[1] += bp
            if g[2] is None or bp > g[2][0]: g[2] = (bp, r, '; '.join(f'{n} {c} ({a})' for n, (a, c) in zip(names, v)))
            o.write(f'{s}\t{r}\t{bp}\t' + '\t'.join(f'{a}\t{c}' for a, c in v) + f'\t{right}\n')
tot = sum(bp for _, bp in regions)
stats = ['both_correct', 'one_correct', 'none_correct', 'true_haplotype_absent', 'no_call']
with open(f'{out}.summary.tsv', 'w') as o:
    o.write('sample\ttool\tregions\t' + '\t'.join(stats) + '\tother\tboth_correct_bp\tboth_correct_bp_fraction\n')
    for s in samples:
        for n in names:
            c = summ[(s, n)]
            o.write(f'{s}\t{n}\t{len(regions)}\t' + '\t'.join(str(c[k]) for k in stats) + f'\t{sum(v for k, v in c.items() if k not in stats)}\t{sbp[(s, n)]}\t{sbp[(s, n)] / tot:.4f}\n')
with open(f'{out}.patterns.tsv', 'w') as o:
    o.write('sample\tright\tregions\tbp\tbp_fraction\tlargest_example\n')
    for (s, right), (k, bp, ex) in sorted(pat.items(), key=lambda kv: (samples.index(kv[0][0]), -kv[1][1])):
        o.write(f'{s}\t{right}\t{k}\t{bp}\t{bp / tot:.4f}\t{ex[1]}: {ex[2]}\n')
log(f'{len(regions)} regions ({tot} bp) x {len(samples)} samples, tools {",".join(names)}')
