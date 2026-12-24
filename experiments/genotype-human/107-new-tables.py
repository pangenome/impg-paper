#!/usr/bin/env python3
"""Tables of the leave-all-out tests (cmrg-new, sv-new): every method next to the best available panel sequences (106-new-best.py), on the sample-regions with
2 true haplotypes. High quality = QV > 33. QVfrac = sum of the two called QVs / sum of the two best QVs, 2 decimals, as the COSIGT paper (class > 0.8). QV lost =
best sum - called sum, halved (per haplotype). A region without a call counts as not high quality, QVfrac 0. Main rows: people without relatives in the panel.
ONLY="PERSON ..." = a try. Usage: 107-new-tables.py SCORE.tsv[,SCORE.tsv...] BEST.tsv PUBLISHED.tsv.gz OUT.tsv [PERSON_WITH_RELATIVE ...]   (score files of 103-score-run.sh)"""
import csv, gzip, os, statistics as st, sys
score, best, pub, out = sys.argv[1:5]; rel = set(sys.argv[5:])
B = {}
for r in csv.DictReader(open(best), delimiter='\t'):
    if r['status'] == 'ok' and r['sample'] in os.environ.get('ONLY', r['sample']).split(): B.setdefault((r['sample'], r['region']), []).append(float(r['QV_best']))
P = {(r['sample'], r['region']): (float(r['QV_1_pred']), float(r['QV_2_pred'])) for r in csv.DictReader(gzip.open(pub, 'rt'), delimiter='\t')}
name = lambda m: {'cosigt.fair': 'cosigt', 'syng.x': 'impg.syng', 'graph.x.fastga': 'impg.fastga', 'graph.x.wfmash': 'impg.wfmash'}.get(m) or (f"locityper-{m[4:].split('--')[0]}" if m.startswith('loc.') else None)
C = {'cosigt.published': P}
for p in score.split(','):
    for r in csv.DictReader(open(p), delimiter='\t'):
        m, k = name(r['method']), (r['sample'], r['region'])
        if m is None or k not in B or 'did not finish' in r['status']: continue
        if r['status'] != 'ok' and not r['status'].startswith('NO_CALL'): raise SystemExit(f'{p}: {k} {m} {r["status"]}')
        C.setdefault(m, {})[k] = (float(r['QV_1']), float(r['QV_2'])) if r['status'] == 'ok' else None
people = {k[0] for k in B}; keys = [k for k in B if k in P]
if not rel <= people: raise SystemExit(f'not in the test: {rel - people}')
print(f'{len(B)} sample-regions with 2 true haplotypes, {len(keys)} also in the published table, {len(people)} people, relatives in the panel: {sorted(rel)}', file=sys.stderr)
with open(out, 'w') as o:
    o.write('people\tmethod\tsample_regions\thaplotypes\tno_call\thigh_qv\thigh_qv_percent\tbest_high_qv\tbest_high_qv_percent\tqvfrac_over_0.8\tqvfrac_percent\tmean_qv_lost\tmedian_qv_lost\n')
    for ks in ([k for k in keys if k[0] not in rel], keys):
        n = len(ks); bh = sum(q > 33 for k in ks for q in B[k])
        for m, c in C.items():
            miss = sum(k not in c for k in ks)
            if miss: print(f'{m}: {miss} of {n} sample-regions absent, left out', file=sys.stderr); continue
            h = sum(q > 33 for k in ks for q in c[k] or ()); f = sum(round(sum(c[k] or (0,)) / sum(B[k]), 2) > .8 for k in ks); l = [(sum(B[k]) - sum(c[k])) / 2 for k in ks if c[k]]
            bad = sum(x < -.02 for x in l)
            if bad: print(f'{m}: {bad} sample-regions above the best available', file=sys.stderr)
            o.write(f"{len({k[0] for k in ks})}\t{m}\t{n}\t{2 * n}\t{sum(c[k] is None for k in ks)}\t{h}\t{50 * h / n:.2f}\t{bh}\t{50 * bh / n:.2f}\t{f}\t{100 * f / n:.2f}\t{st.mean(l):.3f}\t{st.median(l):.3f}\n")
