# The evaluation against the stored calls of impg: same pair, and right haplotypes on tune and hold
import sys; sys.path.insert(0, f'/moosefs/guarracino/impg-paper/genotype-above-2x/features-syng/scripts')
import collections, time, csv, rank
from ev import *
t0 = time.time(); D = load(); log(f'{len(D)} regions loaded in {time.time() - t0:.1f} s, {sum(d["use"].sum() for d in D.values())} person-regions, {sum(len(d["i"]) * d["use"].sum() for d in D.values())} pairs of candidates'); PR = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng'}
print('test', 'input', 'part', 'person_regions', 'haplotypes', 'stored', 'rebuilt', 'same_pair', 'only_common_candidates', 'stored_call_outside_common', sep='\t', flush=True)
for t in TESTS:
    ST = h.stored(t); t1 = time.time()
    for i in INP:
        st = ST[PR[i]]; O = collections.defaultdict(collections.Counter); calls = {}; common = {}
        for r, d in D.items():
            p = pick(d, cosines(d, i, t)); nm = d['names']; Z = rank.load(t, r) if i == 'syng' else None
            for q, s in enumerate(d['people']):
                if not d['use'][q]: continue
                k = str(s), r; c = O[d['part']]; two = str(nm[d['i'][p[q]]]), str(nm[d['j'][p[q]]]); c['n'] += 1; v = st[k]; common[k] = two
                if i == 'syng':
                    z = rank.rank(Z, str(s)); calls[k] = None if z is None else (Z.names[z[0][0]], Z.names[z[1][0]]); m = h.mat('cmrg-hprc', r)
                    c['same'] += v is not None and sorted(map(str, (m.ix(v[0]), m.ix(v[1])))) == sorted(map(str, (m.ix(calls[k][0]), m.ix(calls[k][1])))); c['out'] += v is not None and min(q[1] for q in overlap(list(map(str, nm)), v[:2])) < 0
                else: calls[k] = two; m = h.mat('cmrg-hprc', r); c['same'] += sorted((m.ix(v[0]), m.ix(v[1]))) == sorted((m.ix(two[0]), m.ix(two[1])))
        a = h.score(t, calls); b = h.score(t, common)
        for k, v in a.items():
            if v == 'own': a[k] = st[k][2:]
        for part in ('tune', 'hold'):
            R = {r for r in D if D[r]['part'] == part}; c = O[part]; x = h.count({k: v and v[2:] for k, v in st.items()}, R); print(t, i, part, c['n'], x['n'], x['high'], h.count(a, R)['high'], c['same'], h.count(b, R)['high'], c['out'], sep='\t', flush=True)
    log(f'{t}: {time.time() - t1:.1f} s')
t1 = time.time(); o = tally(D, lambda d, t: cosines(d, 'impgd', t)); log(f'fast count of one rule at four depths: {time.time() - t1:.1f} s, {o}')
