#!/usr/bin/env python3
"""One table of all attempts of ideas/ties: right haplotypes (QV over 33) at 1X, 2X, 5X, 30X on tune (12,318) and, for the fixed rules only, on hold (12,330), person-regions repaired and spoiled against impg today, kept or dropped.
Usage: attempts.py   Out: tables/attempts.tsv (all), tables/attempts.short.tsv (references, fixed rules, the best and the telling variants)"""
import csv, os
T = '/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/ties/tables'; D = ('1X', '2X', '5X', '30X'); read = lambda f: list(csv.DictReader(open(f'{T}/{f}.tsv'), delimiter='\t')); IN = {'impgd': 'impg FastGA', 'impgw': 'impg wfmash', 'syng': 'impg SYNG'}
SRC = [(f, 'in', n) for f, n in (('v1.graph', 'v1'), ('v1.syng', 'v1'), ('v2.graph', 'v2'), ('v2.syng', 'v2'), ('v3', 'v3'), ('v4', 'v4'), ('v9', 'v9'), ('why', 'why'))] + [(f'{n}.{m}', m, n) for n in ('v5', 'v6', 'v7', 'v8', 'v10') for m in ('in', 'out')] + [(f'{n}.{i}.{m}', m, n) for n, I in (('v11', ('impgd', 'syng')), ('v12', ('impgd',)), ('v13', ('impgd', 'impgw', 'syng'))) for i in I for m in ('in', 'out')]
FIX = {'mate-pairs': 'near ties (graphs: cosine within 0.1, SYNG: all pairs) by the likelihood of mate pairs, E 0.05, Q 0.5', 'mate-pairs-ties': 'ties (1e-10) by the likelihood of mate pairs, E 0.05, Q 0.5', 'hidden-edges': 'counts only: hidden edges x complexity^8 in the cosine, near ties (0.003) by the cosine of the hidden edges'}
F = {(p, m): read(f'final.{p}.{m}') for p in ('tune', 'hold') for m in ('in', 'out')}; H = {(m, x['input'], x['rule']): x for m in ('in', 'out') for x in F['hold', m]}; best = {(m, x['input']): sum(int(x[d]) for d in D[2:]) for m in ('in', 'out') for x in F['tune', m] if x['rule'] == 'mate-pairs'}
C = ['input', 'people', 'script', 'what_changed', *(f'tune_{d}' for d in D), *(f'tune_repaired/spoiled_{d}' for d in D), *(f'hold_{d}' for d in D), *(f'hold_repaired/spoiled_{d}' for d in D), 'tune_5X+30X_against_mate-pairs', 'decision']; O = []; who = {'in': 'in the panel', 'out': 'own sequences removed'}
def row(i, m, s, w, x, h, d): v = [int(x[y]) for y in D]; O.append([IN.get(i, i), who[m], s, w, *v, *(x.get(f'rep/spo {y}', '-') for y in D), *([h[y] for y in D] + [h.get(f'rep/spo {y}', '-') for y in D] if h else ['-'] * 8), f"{sum(v[2:]) - best[m, i]:+d}" if (m, i) in best else '-', d])
for m in ('in', 'out'):
    for x in F['tune', m]:
        i, r = x['input'], x['rule']
        if i == 'stored calls' and r in ('cosigt', 'locityper'): row({'cosigt': 'COSIGT', 'locityper': 'Locityper'}[r], m, 'stored', 'stored calls', x, H[m, i, r], 'reference')
        elif i != 'stored calls': row(i, m, 'final', FIX.get(r, r), x, H[m, i, r], 'kept, fixed before the look at hold' if r in FIX and not (i == 'syng' and r == 'mate-pairs-ties') else 'dropped' if r in FIX else 'reference')
for f, m, s in SRC:
    for l in open(f'{T}/{f}.tsv').read().splitlines()[1:]:   # by place, the first tables have other names of the columns
        l = l.split('\t'); assert len(l) == 14; x = dict(zip(('input', 'variant', *D), l[:6]), **{f'rep/spo {d}': y for d, y in zip(D, l[10:])})
        if x['variant'] in ('impg today', 'best pair of the panel'): continue
        i = x['input']; w = x['variant']; alive = s == 'v12' and w.startswith('sum: mask of impg, C 0.3, e 0.03') or s == 'v9' and w == 'edges only: weight complexity ^ 8, copies used'; note = ' (reads of an earlier version, mates with several aligned parts split)' if s in ('v3', 'v4', 'v5') and 'cosine' not in w else ''; row(i, m, s, w + note, x, None, 'alive, not taken to hold' if alive else 'measurement' if s == 'why' else 'dropped')
def write(name, rows):
    with open(f'{T}/{name}.tsv', 'w') as f: print(*C, sep='\t', file=f); [print(*r, sep='\t', file=f) for r in rows]
write('attempts', O); a = lambda i, m, s, w: next(r for r in O if r[0] == IN[i] and r[1] == who[m] and r[2] == s and r[3].startswith(w)); short = [r for r in O if r[2] in ('stored', 'final')]
for i in ('impgd', 'impgw', 'syng'):
    for s, w in (('v1', 'ties: cosine all nodes and edges'), ('v1', 'ties: cosine hidden edges'), ('v1', 'ties: Poisson hidden nodes background 0.05'), ('v1', 'ties: total bases all nodes'), ('v1', 'soft mask 0.03'), ('v1', 'soft mask 1')): short.append(a(i, 'in', s, w))
    if i != 'syng':
        for w in ('nodes and edges: low complexity 0, copies 1', 'nodes and edges: low complexity 0.03, copies 0', 'nodes and edges: low complexity 1, copies 0', 'edges only: low complexity 0.03, copies 0.1', 'hidden under complexity 0.95, copies used', 'edges only: weight complexity ^ 8, copies used'): short.append(a(i, 'in', 'v9', w))
        for w in ('within 0.1: reads, e 0.05, length x 0.5', 'within 0.1: pairs, e 0.05, length x 1'): short.append(a(i, 'in', 'v6', w))
for w in ('sum: mask of impg, C 0.3, e 0.03', 'reads: mask of impg, within 2, e 0.05', 'counts: mask of impg, within 0.003 by hidden edges'): short += [a('impgd', m, 'v12', w) for m in ('in', 'out')]
for i in ('impgd', 'syng'): short += [r for r in O if r[2] == 'why' and r[0] == IN[i] and r[3].startswith('near ties')]
write('attempts.short', short); print('rows', len(O), 'short', len(short), 'bytes', os.path.getsize(f'{T}/attempts.tsv'))
