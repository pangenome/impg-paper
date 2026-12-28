#!/usr/bin/env python3
"""Why the score prefers a divided haplotype, for every call of contigs that holds one. D = the divided haplotype (sum of its contigs), O = the other called one, R = the panel haplotype of one contig with the highest QV for the same true haplotype.
Score = cosine of impg on the features outside of the mask (syncmers and edges, rank.py of genotype-above-2x/features-syng). missing = features with more copies in R than in D, extra = more in D than in R.
fill = D with the missing features of R, trim = D without the extra ones. reads = coverage of the person on these features over the coverage that R + O expects (1 = as expected; other_only = what O alone would give).
Usage: why-divided.py COUNT_PY_DIR FEATURES_SYNG_SCRIPTS COUNT_DIR; writes COUNT_DIR/why.tsv"""
import csv, math, re, sys, numpy as np
sys.path[:0] = sys.argv[1:3]; import count as c, rank as k; h = c.h; D_ = sys.argv[3]
SETS = {'cmrg-hgsvc': 'cmrg-hgsvc', 'cmrg-new': 'cmrg-new', 'sv-hprc': 'sv-hprc', 'sv-new': 'sv-new', 'sv-hgsvc': 'sv-hgsvc'}
def ov(a, b): (x, s, e), (y, u, v) = h.split(a), h.split(b); return max(0, min(e, v) - max(s, u)) if x == y else 0
with open(f'{D_}/why.tsv', 'w') as f:
    print('test', 'sample', 'region', 'divided', 'right', 'QV_right', 'score_D', 'score_R', 'score_fill', 'score_trim', 'features_R', 'missing', 'missing_weight_share', 'reads_missing', 'other_only_missing', 'extra', 'reads_extra', sep='\t', file=f)
    for r in csv.DictReader(open(f'{D_}/changed.tsv'), delimiter='\t'):
        if ';' not in r['contigs_call']: continue
        t, s, g = r['test'], r['sample'], r['region']; Z = k.load(t, g); x = Z.X[Z.samples.index(s)] * Z.w; m = h.mat(h.SET[t], g); T = [m.t[y] for y in h.truth(t)[s, g]]
        dv, o = sorted(r['contigs_call'].split(','), key=lambda n: ';' not in n); row = lambda n: max(range(len(Z.names)), key=lambda i: ov(n, Z.names[i])); miss = [n for n in (*dv.split(';'), o) if max(ov(n, y) for y in Z.names) == 0]
        P = [row(n) for n in dv.split(';') if n not in miss]; M = Z.M
        if o in miss or not P: print(t, s, g, 'not in the stored candidates', miss, file=sys.stderr); continue
        d, other = M[P].sum(0), M[row(o)]; a = T[max((0, 1), key=lambda j: abs(float(r[f'contigs_QV_{j + 1}']) - float(r[f'final_QV_{j + 1}'])))]   # the true haplotype of D: the one whose QV changes when all contigs are written
        w = [(m.q[m.ix(n), a], -i) for i, n in enumerate(Z.names) if i not in P and m.ix(n) is not None]; q, i = max(w); R = M[-i]
        def score(v): y = (v + other) * Z.w; z = np.linalg.norm(x) * np.linalg.norm(y); return float(x @ y / z)
        G, E = R > d, d > R; C = (R == d) & (R + other > 0) & (Z.w > 0); per = Z.X[Z.samples.index(s)][C].sum() / (R + other)[C].sum(); X = Z.X[Z.samples.index(s)]; e = lambda S, v: X[S].sum() / (per * v[S].sum()) if S.any() and v[S].sum() else float('nan')
        print(t, s, g, dv, Z.names[-i], f'{q:.1f}', *(f'{score(v):.5f}' for v in (d, R, np.maximum(d, R), np.minimum(d, R))), int((R > 0).sum()), int(G.sum()), f'{((R - d)[G] * Z.w[G]**2).sum() / (R * Z.w**2).sum():.4f}', f'{e(G, R + other):.3f}', f'{other[G].sum() / max((R + other)[G].sum(), 1):.3f}', int(E.sum()), f'{e(E, d + other):.3f}', sep='\t', file=f)
