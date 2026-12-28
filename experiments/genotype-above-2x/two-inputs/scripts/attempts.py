#!/usr/bin/env python3
"""Tables of the attempts.
  tables/attempts.tsv      the main attempts, all from one run (grid/v22.tune.npz): what changed, right haplotypes on tune in the panel and without the own sequences, person-regions repaired and spoiled beside the present impg on FastGA and on SYNG, hold only for the fixed rules, kept or dropped. COSIGT, Locityper and the present impg first
  tables/attempts.all.tsv  every rule that we counted on tune, from the logs
Usage: attempts.py"""
import csv, glob, re, runpy
from common import *
DE = ('1X', '2X', '5X', '30X'); TS = list(DEP); rows = lambda f: list(csv.DictReader(open(f), delimiter='\t'))
high = {(x['part'], x['rule'], x['test']): int(x['over_33']) for p in ('tune', 'hold') for x in rows(f'{W}/tables/{p}.high.tsv')}; change = {(x['part'], x['rule'], x['test'], x['beside']): (x['repaired'], x['spoiled']) for p in ('tune', 'hold') for x in rows(f'{W}/tables/{p}.change.tsv')}
v = runpy.run_path(f'{W}/scripts/v22.py'); z = np.load(f'{W}/grid/v22.tune.npz'); O = z['right'].sum(0); nJ, nC = len(v['J']), len(v['C']); at = {n: nJ + q for q, n in enumerate(v['R'])}; at |= {list(v['R'])[c]: nJ + nC + q for q, (c, _, _) in enumerate(v['E'])}; bad = 0
head = ['rule', 'what_changed', 'kept_or_dropped', *(f'tune_{d}' for d in DE), *(f'tune_without_own_{d}' for d in DE), *(f'tune_{a}_beside_fastga_{d}' for a in ('repaired', 'spoiled') for d in DE), *(f'tune_{a}_beside_syng_{d}' for a in ('repaired', 'spoiled') for d in DE), *(f'hold_{d}' for d in DE), *(f'hold_without_own_{d}' for d in DE)]; h21 = np.load(f'{W}/grid/v21.hold.npz'); L = [str(x) for x in h21['rules']]; Y = h21['right'].sum(0); u = '1 u + 1 r + 2 g + 0.5 m'   # without own: the two sequences of the person are taken out of the candidates
hold_own = {'present FastGA': 'present FastGA', 'present wfmash': 'present wfmash', 'present SYNG': 'present SYNG', 'cosines': '1 present FastGA + 1 present SYNG', 'two': f"expected ('slow', 1) T=12 of ({u})", 'one.syng': "expected ('slow', 60, 'syng') T=6 of (1 u + 1 r)"}; hold_own = {k: Y[L.index(l), 4:8].tolist() for k, l in hold_own.items()}
out = [['most possible', 'all haplotypes, and without the own sequences the haplotypes over QV 33 of the best pair left (logs/y1.log)', 'limit', *[12318] * 4, *[8436] * 4, *[''] * 16, *[12330] * 4, *[8570] * 4]]
for n, t in (('cosigt', 'COSIGT, stored calls'), ('locityper', 'Locityper 1.8.2, stored calls'), ('fastga', 'impg today on the graph from FastGA, stored calls'), ('wfmash', 'impg today on the graph from wfmash, stored calls'), ('syng', 'impg today on the SYNG index, stored calls')): out.append([n, t, 'present', *(high['tune', n, x] for x in TS), *[''] * 20, *(high['hold', n, x] for x in TS), *[''] * 4])
for n, (_, _, what, keep) in v['R'].items():
    o = O[at[n]]; hold = [high.get(('hold', n, x), '') for x in TS]; tune = [high.get(('tune', n, x), o[q]) for q, x in enumerate(TS)]; bad += sum(a != b for a, b in zip(tune, o)); rs = [change['tune', n, x, b][k] if ('tune', n, x, b) in change else o[y + 4 * k + q] for b, y in (('fastga', 12), ('syng', 20)) for k in (0, 1) for q, x in enumerate(TS)]; out.append([n, what, keep, *tune, *o[4:8], *rs, *hold, *hold_own.get(n, [''] * 4)])   # counts of harness.py for the rules that have calls
    for q, x in enumerate(TS):
        for b, y in (('fastga', 12), ('syng', 20)):
            if ('tune', n, x, b) in change and change['tune', n, x, b] != (str(o[y + q]), str(o[y + 4 + q])): bad += 1; log(f'{n} {x} beside {b}: {change["tune", n, x, b]} by harness, {o[y + q], o[y + 4 + q]} by the grid')
y = np.load(f'{W}/grid/v23.tune.npz'); L = [str(x) for x in y['rules']]; one, two = '1 u0 + 1 r0', '2 g0 + 0.5 m0'; full = f'{one} + {two}'; e = lambda x: f"expected ('slow', 1) T=12 of ({x})"; ref = y['right'][:, L.index(e(full))]   # attempts after the look at hold, on tune only
for n, l, what, keep in (('limit of a group 18', e('1 u18 + 1 r18 + 2 g18 + 0.5 m18'), 'the best rule, all features with the same copies on every candidate together take at most 18 from a pair', 'dropped, fewer'), ('limit of a group 60', e('1 u60 + 1 r60 + 2 g60 + 0.5 m60'), 'the same with 60, best of 8 limits', 'kept as an idea, found after the look at hold, so hold was not looked at'),
        ('limit of a group 60, SYNG alone', "expected ('slow', 60, 'syng') T=6 of (1 u60 + 1 r60)", 'the same with SYNG alone', 'kept as an idea, as above'), ('an input can be wrong', L[[x.startswith('1 mix1e-08(') for x in L].index(True)], 'each input says nothing about the pair with probability 1e-8, best of 4, without the decision', 'dropped, fewer than + repeats'), ('limit of an input 500', e(f'1 bound500({one}) + 1 bound500({two})'), 'each input takes at most 500 from a pair, best of 6 limits', 'dropped, no gain')):
    q = L.index(l); a = y['right'][:, q]; o = a.sum(0); out.append([n, what, keep, *o[:8], *o[12:28], *[''] * 8]); d = a - ref; log(f'{n} minus two, 1X 2X 5X 30X in the panel, then without the own sequences: ' + ' '.join(f'{d[:, k].sum():+d} ({(len(d) * d[:, k].var(ddof=1)) ** .5:.0f})' for k in range(8)))
with open(f'{W}/tables/attempts.tsv', 'w') as f: [print(*x, sep='\t', file=f) for x in [head, *out]]
log(f'attempts.tsv: {len(out)} rows, {bad} numbers that differ between the grid and the count of the calls by harness.py')
A = []
for f, kind in [(f'{W}/logs/explore1.log', 'e1')] + [(f'{W}/logs/{x}.log', 'e2') for x in ('base2', 'base3', 'explore4')] + [(g, 'grid') for g in sorted(glob.glob(f'{W}/logs/v*.log'), key=lambda g: int(re.search(r'v(\d+)', g)[1])) if 'stopped' not in g] + [(f'{W}/logs/z3.log', 'grid'), (f'{W}/logs/z8.log', 'grid')]:
    n0 = len(A); s = {'z3': 'v22', 'z8': 'v23'}.get(os.path.basename(f)[:-4], os.path.basename(f)[:-4]); hold = False
    for l in open(f):
        hold = 'hold regions,' in l or hold and 'tune regions,' not in l; c = l.rstrip('\n').split('\t')
        if hold: continue
        if kind == 'e1' and len(c) == 8 and c[3].isdigit(): A.append([s, f'{c[0]} {c[1]} {c[2]}', *c[3:7], *[''] * 4])
        elif 6 <= len(c) <= 8 and all(x.isdigit() for x in c[:5]): A.append([s, ' '.join(c[5:]), *c[:4], *[''] * 4])
        elif len(c) == 15 and all(x.isdigit() for x in c[:14]): A.append([s, c[14], *c[:4], *c[5:9]])
    log(f'{s}: {len(A) - n0} rules')
with open(f'{W}/tables/attempts.all.tsv', 'w') as f: print('log', 'rule', *(f'tune_{d}' for d in DE), *(f'tune_without_own_{d}' for d in DE), sep='\t', file=f); [print(*x, sep='\t', file=f) for x in A]
log(f'attempts.all.tsv: {len(A)} rows')
