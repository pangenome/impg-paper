#!/usr/bin/env python3
"""Question 4: every constant of the rule changed by minus and plus 30 percent, one at a time, right haplotypes at 5X and 30X on all regions. Nothing is chosen here.
rule.py is loaded with one constant changed (each change must hit its text exactly once), the constants of fit.cpp come from variants.sh. The base must give the stored calls of the rule.
Usage: steady.py PROCESSES OUT.tsv TEST...   OUT.tsv: test, input, parameter, value, region, haplotypes over 33, up to 17, repaired and spoiled against the base, called pairs changed, haplotypes of calls without a QV"""
import collections, os, sys, tempfile, time, types
R0 = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [R0]
from base import *
from concurrent.futures import ProcessPoolExecutor, as_completed
TMP = '/scratch/guarracino/tmp/impg-paper/above2x'; SRC = open(f'{R0}/rule/rule.py').read(); BASE = dict(ETA='.01', ALPHA='.15', KAPPA='.5', PHI='.2', CLOSE='1000', BOTH='.1', HOLD='.3')
LINE = 'ETA, ALPHA, KAPPA, PHI, CLOSE, BOTH, HOLD = .01, .15, .5, .2, 1000, .1, .3'
MOD = {}
def module(**x):   # rule.py with other constants
    y = {**BASE, **{k: v for k, v in x.items() if k in BASE}}; s = SRC; assert s.count(LINE) == 1; s = s.replace(LINE, ', '.join(y) + ' = ' + ', '.join(y.values()))
    for k, a, b in (('TOP', '[:400]', '[:%s]'), ('CAP', 'range(26)])', 'np.minimum(range(26), %s)])')):
        if k in x: assert s.count(a) == 1, k; s = s.replace(a, b % x[k])
    m = types.ModuleType('rule'); m.__file__ = f'{R0}/rule/rule.py'; sys.modules['rule'] = m; exec(compile(s.replace('cache=True, ', ''), m.__file__, 'exec'), m.__dict__); m.fit0 = m.fit; m.sums, m.expected = (MOD['base'].sums, MOD['base'].expected) if MOD else (m.sums, m.expected); return m   # sums and expected get every constant as an argument, so one compiled copy serves all
SCORE = [(k, f'{f * float(v):g}', {k: f'{f * float(v):g}'}) for k, v in BASE.items() for f in (.7, 1.3)] + [('TOP', v, {'TOP': v}) for v in ('280', '520')] + [('CAP', '17', {'CAP': '17'})] + [(f'{k}_piece', v, {k: v}) for k, v in (('KAPPA', '0'), ('KAPPA', '1'), ('PHI', '0'), ('ALPHA', '0'))]   # C is one byte with 0.1 nat per step, so its limit of 25 nats cannot go up. _piece = a piece left out or the full length term, to check the numbers of the part rule
FIT = {l.split()[0]: l.split() for l in open(f'{R0}/fits/list')}   # name, parameter, value, inputs, reads (1 = the fits of the reads change too)
def region(a):
    t, r, J = a; cache = {}; rows = []; where = 'base'
    def load(m):
        def fit(*x):
            d = where if where == 'base' or x[2] == 'virtual' or FIT[where][4] == '1' else 'base'; k = d, x[0], x[1], x[2]
            if k not in cache: m.HERE = f'{R0}/fits/{d}'; cache[k] = m.fit0(*x)
            return cache[k]
        m.fit = fit; return m
    M = mat(SET[t], r); first = {}
    def count(i, k, v, C):
        q = {p: M.pair(c, J[p]) for p, c in C.items()}; b = first.setdefault(i, (q, C)); nan = sum(x[0] + x[1] != x[0] + x[1] for x in q.values())
        rows.append((t, i, k, v, r, sum(map(hi, q.values())), sum(map(lo, q.values())), sum(hi(q[p]) > hi(b[0][p]) for p in q), sum(hi(q[p]) < hi(b[0][p]) for p in q), sum(sorted(C[p]) != sorted(b[1][p]) for p in q), 2 * nan)); return C
    with tempfile.TemporaryDirectory(prefix='losses.', dir=TMP) as tmp:
        def run(k, v, inputs, both=False):
            I = {i: u.Input(i, t, r, tmp) for i in inputs}; S = {i: {p: s.score(p)[0] for p in J} for i, s in I.items()}; out = {}
            if k != 'BOTH':
                for i, s in I.items(): out[i] = count(i, k, v, {p: u.call(s, S[i][p], p)[:2] for p in J})
            if both:   # the two inputs together, as in one() of rule.py
                g, y = I['impgd'], I['syng']; o = u.overlap(g.names, y.names); C = {}
                for p in J:
                    A = S['impgd'][p]
                    if A is not None and S['syng'][p] is not None: B = np.where((o[:, None] < 0) | (o < 0), np.nan, S['syng'][p][np.ix_(o, o)]); A = A + u.BOTH * np.where(np.isnan(B), np.nanmin(B), B)
                    C[p] = u.call(g, A, p)[:2]
                out['impgd+syng'] = count('impgd+syng', k, v, C)
            return out
        IN = ('impgd', 'impgw', 'syng'); u = load(MOD['base']); base = run('base', '', IN, True)
        for k, v, x in SCORE: u = load(MOD[k, v]); run(k, v, ('impgd', 'syng') if k == 'BOTH' else IN, k == 'BOTH')
        u = load(MOD['base'])
        for d, x in FIT.items():
            if d != 'base': where = d; run(x[1], x[2], x[3].split(','))
    return t, r, base, rows
if __name__ == '__main__':
    n, out, *A = sys.argv[1:]; t0 = time.time(); log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", flush=True); log(f'start {A}, {n} processes, {len(SCORE)} changes of rule.py, {len(FIT) - 1} of fit.cpp'); W = []; N = {}; only = os.environ.get('REGIONS', '').split()
    MOD['base'] = module(); MOD.update({(k, v): module(**x) for k, v, x in SCORE}); b = MOD['base']; b.sums(np.zeros((1, 3), 'u1'), np.ones(1), np.ones(1), b.LN); b.expected(np.ones(1), np.zeros(1, int), np.zeros(1, int), np.ones((1, 1)))   # compiled before the fork
    for t in A:
        T = stored(t)[0]; by = collections.defaultdict(dict); [by[k[1]].__setitem__(k[0], v) for k, v in T.items()]; W += [(t, r, J) for r, J in by.items() if not only or r in only]; N[t] = {i: calls(t, f'rule.{i}') for i in ('impgd', 'impgw', 'syng', 'impgd+syng')}
    W.sort(key=lambda x: (x[0] != 'cmrg-hprc', -kb(x[1]))); same = collections.Counter(); H = ('test', 'input', 'parameter', 'value', 'region', 'over_33', 'to_17', 'repaired', 'spoiled', 'pairs_changed', 'without_QV')
    with ProcessPoolExecutor(int(n)) as ex, open(out, 'w') as f:
        print(*H, sep='\t', file=f)
        for j, y in enumerate(as_completed([ex.submit(region, x) for x in W])):
            t, r, base, rows = y.result(); [print(*x, sep='\t', file=f) for x in rows]; f.flush(); [same.update({(t, i, N[t][i][p, r] == c): 1}) for i, C in base.items() for p, c in C.items()]
            if j % 50 == 0: log(f'{j + 1} of {len(W)} regions')
    log(f'base against the stored calls (True = same): {dict(same)}'); assert all(k[2] for k in same); log(f'end, {time.time() - t0:.0f} s')
