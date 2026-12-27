#!/usr/bin/env python3
# Right haplotypes (QV > 33) of the three variants of the trial of the older genotyping fixes, by lookup (genotype-above-2x/scripts/harness.py): 38 people, 326 CMRG regions, 30X, SYNG
import collections, glob, sys
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
O = '/moosefs/guarracino/impg-paper/genotype-human-oldbugs'; Q = {}; C = {}; st = h.stored('cmrg-hprc')['syng']
for v in ('old', 'new', 'new1'):
    c = {}
    for f in glob.glob(f'{O}/{v}/all/run/syng/*/*.default.calls.tsv'):
        s = f.rsplit('/', 1)[1].split('.')[0]
        for l in open(f):
            if l[0] == '#': continue
            x = l.rstrip('\n').split('\t'); n = x[10].split(','); c[s, f"{x[2].split('#')[-1]}_{x[3]}_{x[4]}"] = tuple(n) if len(n) == 2 and ':' in n[0] else None
    C[v] = c; Q[v] = h.score('cmrg-hprc', c); Q[v] = {k: (st[k][2:] if q == 'own' and st.get(k) else q) for k, q in Q[v].items()}
    print(v, 'rows', len(c), dict(h.count(Q[v])))
hi = lambda q: 0 if q is None or q == 'own' else sum(x > 33 for x in q)
for v in ('new', 'new1'):
    d = collections.Counter(); reg = collections.Counter()
    for k in Q['old']:
        a, b = hi(Q['old'][k]), hi(Q[v].get(k)); d['same names' if set(C['old'][k] or ()) == set(C[v].get(k) or ()) else 'other names'] += 1; d['better' if b > a else 'worse' if b < a else 'equal'] += 1
        if a != b: reg[k[1]] += b - a
    print(v, dict(d), 'regions, right haplotypes gained:', reg.most_common(8), 'lost:', reg.most_common()[:-9:-1])
