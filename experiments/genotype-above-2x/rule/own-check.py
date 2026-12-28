"""own.py against the QVs of the paper for calls of impg today that are own sequences: the sum of the two QVs of each person-region, where both true sequences are within 10%"""
import csv, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, __file__.rsplit('/', 1)[0]); import own
h = own.h
if __name__ == '__main__':
    for t in ('cmrg-hgsvc', 'cmrg-new', 'sv-hgsvc'):
        S = [r for r in csv.DictReader(open(f'{h.G}/features-syng/scores5fac/{t}.syng.score.tsv'), delimiter='\t') if r['status'] == 'ok' and 'own' in r['pred_source'] and (r['sample'], r['region']) in h.truth(t)]; st = h.SET[t]; W = {}
        for r in S:
            for n, s in zip((r['pred_1'], r['pred_2']), r['pred_source'].split(',')):
                if s == 'own_sequence': W.setdefault((st, r['region']), {}).setdefault(n, set()).update((r['true_1'], r['true_2']))
        with ProcessPoolExecutor(8) as ex: Q = {x[1:4]: x[4] for v in ex.map(own.region, [(*k, v) for k, v in W.items()]) for x in v}
        d = []; far = 0; hi = [0, 0]
        for r in S:
            m = h.mat(st, r['region']); V = [[Q[r['region'], n, x] if s == 'own_sequence' else float(m.q[m.p[n], m.t[x]]) for x in (r['true_1'], r['true_2'])] for n, s in zip((r['pred_1'], r['pred_2']), r['pred_source'].split(','))]
            if min(map(min, V)) < 0 or 5 in sum(V, []): far += 1; continue
            q = max(((V[0][0], V[1][1]), (V[0][1], V[1][0])), key=sum); o = float(r['QV_1']), float(r['QV_2']); d.append(abs(sum(q) - sum(o))); hi[0] += sum(x > 33 for x in q); hi[1] += sum(x > 33 for x in o)
        print(t, f'{len(S)} person-regions with an own sequence, {len(d)} compared, {far} with a distance over 10%, largest difference of the sum of the two QVs {max(d, default=0):.4f}, over 33: {hi[0]} by own.py, {hi[1]} in the paper table', flush=True)
