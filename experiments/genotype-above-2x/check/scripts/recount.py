#!/usr/bin/env python3
"""The table of the nine tests counted again without harness.py and count.py. COSIGT and Locityper: QVs of the stored score tables. Rule and impg today: QVs of original.py (compute_qv on the sequences), beside the stored QVs of impg today.
Usage: recount.py ORIG_DIR OUT_PREFIX [TEST...]   ORIG_DIR/SET.tsv from original.py, no TEST = the nine tests
Out: OUT_PREFIX.nine.tsv (test, scope, class, program, n), OUT_PREFIX.pairs.tsv (per test and input: person-regions, equal pairs, repaired, spoiled), OUT_PREFIX.lookup.tsv (original program against the lookup)"""
import collections, csv, os, sys, numpy as np
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; S = f'{G}/in/scores'; O, out, *only = sys.argv[1:]; csv.field_size_limit(10 ** 9)
SET = {'cmrg-1X': 'cmrg-hprc', 'cmrg-2X': 'cmrg-hprc', 'cmrg-5X': 'cmrg-hprc', 'cmrg-hprc': 'cmrg-hprc', 'cmrg-hgsvc': 'cmrg-hgsvc', 'cmrg-new': 'cmrg-new', 'sv-hprc': 'sv-hprc', 'sv-hgsvc': 'sv-hgsvc', 'sv-new': 'sv-new'}
SET = {t: SET[t] for t in only or SET}
REL = {'cmrg-new': {'HG01891', 'HG03453'}, 'sv-new': {'HG00731', 'HG00732', 'HG01890', 'HG03452'}}; INP = ('impgd', 'impgw', 'syng', 'impgd+syng', 'impgw+syng'); NOW = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng', 'impgd+syng': 'fastga', 'impgw+syng': 'wfmash'}
def rows(f): return list(csv.DictReader(open(f), delimiter='\t'))
def table(t, p):   # stored score table of one program: {(person, region): (true_1, true_2, pred_1, pred_2, QV_1, QV_2) or true names with None}
    one = {'cmrg-hprc': 'r38.score.tsv', 'sv-hgsvc': 'sv.complete.score.tsv'}.get(t); f = f'{S}/{t}.loc.1.8.2--hd612981_0.score.tsv' if p == 'locityper' else f'{G}/features-syng/scores5fac/{t}.syng.score.tsv' if p == 'syng' and t in ('cmrg-hgsvc', 'cmrg-new', 'sv-hgsvc') else f'{S}/{one or f"{t}.{p}.score.tsv"}'
    want = {'cosigt': ('cosigt.fair',), 'fastga': ('graph.r38.fastga', 'graph.sv.fastga', 'graph.x.fastga'), 'wfmash': ('graph.r38.wfmash', 'graph.sv.wfmash', 'graph.x.wfmash'), 'syng': ('syng.r38', 'syng.sv', 'syng.x')}.get(p); D = {}; seen = collections.Counter()
    for x in rows(f):
        seen[x['method']] += 1
        if (x['method'] not in want) if want else not x['method'].startswith('loc.'): continue
        if x['status'].startswith('truth_') or x['sample'] == 'HG00514' or x['sample'] in REL.get(t, ()): continue
        k = x['sample'], x['region']; assert k not in D, (f, k); D[k] = (x['true_1'], x['true_2'], x['pred_1'], x['pred_2'], float(x['QV_1']), float(x['QV_2'])) if x['status'] == 'ok' else None
    assert D, (f, dict(seen)); return D
def cls(v): return 'over33' if v > 33 else 'to17' if v <= 17 else 'between'
C = collections.Counter(); RG = []; W = []; X = []; Q = {}
for t, st in SET.items():
    if st not in Q: Q[st] = {(x['region'], x['called'], x['true']): float(x['QV']) for x in rows(f'{O}/{st}.tsv')}; near = {(x['region'], x['called']): x['scored_as'] for x in rows(f'{O}/{st}.tsv')}
    q = Q[st]; T = {p: table(t, p) for p in ('cosigt', 'locityper', 'fastga', 'wfmash', 'syng')}; true = {k: v[:2] for p in T for k, v in T[p].items() if v}; K = set(T['cosigt']); assert all(set(v) == K for v in T.values()) and K == set(true), {p: len(v) for p, v in T.items()}
    reg = sorted({k[1] for k in K}, key=lambda r: (r.split('_')[0], int(r.split('_')[1]))); hold = set(reg[1::2]); iv = lambda r: (r.split('_')[0], int(r.split('_')[1]), int(r.split('_')[2])); far = {r for r in hold if all(iv(r)[0] != iv(u)[0] or max(iv(r)[1], iv(u)[1]) - min(iv(r)[2], iv(u)[2]) >= 100000 for u in reg[::2])};   # hold regions with no tune region within 100 kb
    ln = {r: int(r.split('_')[2]) - int(r.split('_')[1]) for r in reg}
    def pair(k, a, b): u, v = true[k]; x = [q[k[1], a, u], q[k[1], b, v]]; y = [q[k[1], a, v], q[k[1], b, u]]; return x if sum(x) >= sum(y) else y
    def add(name, V):
        for k in K:
            for s in ('all', 'hold' if k[1] in hold else 'tune', 'under12' if ln[k[1]] < 12000 else 'over12', *(['far'] if k[1] in far else [])):
                C[t, s, 'n', name] += 2
                if V[k] is None: C[t, s, 'to17', name] += 2
                else:
                    for v in V[k]: C[t, s, cls(v), name] += 1
    for p in ('cosigt', 'locityper'): add(p, {k: v and v[4:] for k, v in T[p].items()})
    now = {p: {k: v and pair(k, v[2], v[3]) for k, v in T[p].items()} for p in ('fastga', 'wfmash', 'syng')}
    for p in now: add(f'{p}_now', now[p]); add(f'{p}_now_stored', {k: v and v[4:] for k, v in T[p].items()})
    hi = lambda v: sum(x > 33 for x in v) if v else 0; mz = {}
    for i in INP:
        D = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in rows(f"{G}/rule/calls/{'allw' if 'impgw' in i else 'all'}.{t}.rule.{i}.tsv")}; assert K <= set(D), (t, i); V = {k: pair(k, *D[k]) for k in K}; add(f'{i}_new', V); P = NOW[i]; N = now[P]; bn = lambda k, n: near.get((k[1], n), n) if near.get((k[1], n)) != 'own_sequence' else n
        same = {k for k in K if T[P][k] and sorted(bn(k, n) for n in D[k]) == sorted(bn(k, n) for n in T[P][k][2:4])}; dif = K - same; W.append((t, i, len(K), len(same), len(dif), sum(hi(V[k]) for k in dif), sum(hi(N[k]) for k in dif), sum(hi(V[k]) > hi(N[k]) for k in K), sum(hi(V[k]) < hi(N[k]) for k in K)))
        by = collections.defaultdict(lambda: [0] * 5)
        for k in K: v = by[k[1]]; v[0] += 2; v[1] += hi(N[k]); v[2] += hi(V[k]); lo = lambda q: 2 if not q else sum(x <= 17 for x in q); v[3] += lo(N[k]); v[4] += lo(V[k])
        RG += [(t, i, r, 'hold' if r in hold else 'tune', *v) for r, v in sorted(by.items())]
        for k in K:   # the original program against the lookup
            for n in D[k]:
                m = bn(k, n)
                if (st, k[1]) not in mz: z = np.load(f'{G}/qv/{st}/{k[1]}.npz'); mz[st, k[1]] = {str(a): i for i, a in enumerate(z['panel'])}, {str(a): i for i, a in enumerate(z['truth'])}, z['qv']
                a, b, e = mz[st, k[1]]
                for u in true[k]: X.append((t, i, m in a, q[k[1], n, u], float(e[a[m], b[u]]) if m in a else None))
    print(t, 'done', flush=True)
with open(f'{out}.nine.tsv', 'w') as f: print('test', 'scope', 'class', 'program', 'haplotypes', sep='\t', file=f); [print(*k, v, sep='\t', file=f) for k, v in sorted(C.items())]
with open(f'{out}.pairs.tsv', 'w') as f: print('test', 'input', 'person_regions', 'same_pair_as_impg_today', 'other_pair', 'right_rule_in_other', 'right_today_in_other', 'repaired', 'spoiled', sep='\t', file=f); [print(*w, sep='\t', file=f) for w in W]
with open(f'{out}.regions.tsv', 'w') as f: print('test', 'input', 'region', 'part', 'haplotypes', 'right_today', 'right_rule', 'to17_today', 'to17_rule', sep='\t', file=f); [print(*r, sep='\t', file=f) for r in RG]
with open(f'{out}.lookup.tsv', 'w') as f:
    print('test', 'input', 'QVs', 'no_lookup', 'lookup_over_the_limit', 'largest_difference', 'other_side_of_33', 'other_side_of_17', sep='\t', file=f)
    for t in SET:
        for i in INP: v = [x for x in X if x[0] == t and x[1] == i]; l = [x for x in v if x[2] and x[4] >= 0]; far = [x for x in v if x[2] and x[4] < 0]; print(t, i, len(v), sum(not x[2] for x in v), len(far), f'{max(abs(x[3] - x[4]) for x in l):.4f}', sum((x[3] > 33) != (x[4] > 33) for x in l) + sum(x[3] > 33 for x in far), sum((x[3] > 17) != (x[4] > 17) for x in l) + sum(x[3] > 17 for x in far), sep='\t', file=f)
