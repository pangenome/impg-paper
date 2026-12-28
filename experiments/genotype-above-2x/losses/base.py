"""Loader and counts of the part "losses", written without the count.py of the part rule. Inputs: the stored score tables, the QV matrices, the calls of the rule.
right(sample-region) = as many haplotypes with QV over 33 as the best pair of the panel has: two for a person in the panel, zero to two for a new person"""
import collections, csv, os, re
from functools import lru_cache
import numpy as np
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; S = f'{G}/in/scores'; ME = f'{G}/losses'; TESTS = ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc', 'cmrg-hgsvc', 'cmrg-new', 'sv-hprc', 'sv-hgsvc', 'sv-new')
SET = {**{t: t for t in TESTS}, 'cmrg-1X': 'cmrg-hprc', 'cmrg-2X': 'cmrg-hprc', 'cmrg-5X': 'cmrg-hprc'}; REL = {'cmrg-new': ('HG01891', 'HG03453'), 'sv-new': ('HG00731', 'HG00732', 'HG01890', 'HG03452')}
ONE = {'cmrg-hprc': 'r38.score.tsv', 'sv-hgsvc': 'sv.complete.score.tsv'}   # these two tests have one file for COSIGT and impg
METHOD = {p: re.compile(x).fullmatch for p, x in (('cosigt', r'cosigt\.fair'), ('locityper', r'loc\.[\d.]+--\w+'), ('fastga', r'graph\.(r38|sv|x)\.fastga'), ('wfmash', r'graph\.(r38|sv|x)\.wfmash'), ('syng', r'syng\.(r38|sv|x)'))}   # the score files hold older runs too, under other names
RULE = {'rule.impgd': ('all', 'fastga'), 'rule.impgw': ('allw', 'wfmash'), 'rule.syng': ('all', 'syng'), 'rule.impgd+syng': ('all', 'fastga'), 'rule.impgw+syng': ('allw', 'wfmash')}   # calls, and the present impg on the same input
def read(f, d='\t'): return csv.DictReader(open(f), delimiter=d)
def place(n): c, x = n.split('(')[0].rsplit(':', 1); a, b = x.split('-'); return c, int(a), int(b)
def bases(n): return (lambda x: x[2] - x[1])(place(n))
def kb(r): return (int(r.split('_')[2]) - int(r.split('_')[1])) / 1000
@lru_cache(None)
def stored(t):   # truth {(sample, region): (name, name)}, {program: {key: (QV, QV) or None}}, {program: {key: names}}, {region: gene}
    T, Q, N, gene = {}, {p: {} for p in METHOD}, {p: {} for p in METHOD}, {}; F5 = f'{G}/features-syng/scores5fac/{t}.syng.score.tsv'
    for p, is_p in METHOD.items():
        f = f'{S}/{t}.loc.1.8.2--hd612981_0.score.tsv' if p == 'locityper' else F5 if p == 'syng' and os.path.exists(F5) else f'{S}/{ONE[t]}' if t in ONE else f'{S}/{t}.{p}.score.tsv'; seen = collections.Counter()
        for r in read(f):
            if not is_p(r['method']) or r['status'].startswith('truth_') or r['sample'] == 'HG00514' or r['sample'] in REL.get(t, ()): continue
            k = r['sample'], r['region']; seen[k] += 1; gene[r['region']] = r['gene']
            if r['status'] == 'not_in_published_table': continue
            if 'NA' not in (r['true_1'], r['true_2']): assert T.setdefault(k, (r['true_1'], r['true_2'])) == (r['true_1'], r['true_2']), k   # a row without a call has no truth
            ok = r['status'] == 'ok'; Q[p][k] = (float(r['QV_1']), float(r['QV_2'])) if ok else None; N[p][k] = (r['pred_1'], r['pred_2']) if ok else None
        assert max(seen.values()) == 1, (t, p, 'two rows for one person and region')
    assert all(k in T for q in Q.values() for k in q), t; return T, Q, N, gene
OWN = {tuple(l.split('\t')[:4]): max(float(l.rstrip().split('\t')[4]), 5.) for l in open(f'{G}/rule/tables/own.tsv')}
class Mat:   # QV of every panel sequence against every true haplotype of a region
    def __init__(s, st, r):
        z = np.load(f'{G}/qv/{st}/{r}.npz'); s.st, s.r = st, r; s.names = [str(x) for x in z['panel']]; s.at = {n: i for i, n in enumerate(s.names)}; s.true = {str(n): i for i, n in enumerate(z['truth'])}; s.q = np.where(z['qv'] < 0, 5., z['qv']); s.by = collections.defaultdict(list)
        for i, n in enumerate(s.names): c, a, b = place(n); s.by[c].append((a, b, i))
    def find(s, n):   # the panel sequence that overlaps a called name most
        if n in s.at: return s.at[n]
        c, a, b = place(n); o = [(min(b, y) - max(a, x), i) for x, y, i in s.by.get(c, ())]; m = max(o, default=(0, None)); return m[1] if m[0] > 0 else None
    def one(s, n, t): i = s.find(n); return float(s.q[i, s.true[t]]) if i is not None else OWN.get((s.st, s.r, n, t), float('nan'))
    def pair(s, call, T):   # QVs of a called pair, best of the two ways to match
        a, b, c, d = s.one(call[0], T[0]), s.one(call[1], T[1]), s.one(call[0], T[1]), s.one(call[1], T[0]); return (a, b) if not a + b < c + d else (c, d)
    def best(s, T): return [int(s.q[:, s.true[t]].argmax()) for t in T]
@lru_cache(700)
def mat(st, r): return Mat(st, r)
hi = lambda v: 0 if v is None else int((v[0] > 33) + (v[1] > 33)); lo = lambda v: 2 if v is None else int((v[0] <= 17) + (v[1] <= 17))
def calls(t, rule): return {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in read(f'{G}/rule/calls/{RULE[rule][0]}.{t}.{rule}.tsv')}
@lru_cache(None)
def scored(t):   # stored(t) with the calls of the rule added, and target {key: haplotypes over 33 of the best pair of the panel}
    T, Q, N, gene = stored(t); Q, N = dict(Q), dict(N); target = {k: sum(float(mat(SET[t], k[1]).q[i, mat(SET[t], k[1]).true[x]]) > 33 for i, x in zip(mat(SET[t], k[1]).best(v), v)) for k, v in sorted(T.items(), key=lambda x: x[0][1])}
    for rule in RULE: c = calls(t, rule); N[rule] = {k: c[k] for k in T}; Q[rule] = {k: mat(SET[t], k[1]).pair(c[k], T[k]) for k in sorted(T, key=lambda k: k[1])}
    return T, Q, N, gene, target
def order(r): c, a, _ = r.split('_'); return c, int(a)
def part(t): return {r: ('tune', 'hold')[i % 2] for i, r in enumerate(sorted({k[1] for k in stored(t)[0]}, key=order))}
