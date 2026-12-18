#!/usr/bin/env python3
"""FastGA variants against graph.fair and graph.wfmash (40-fastga-variants.sh question), from a 07-score.py table (FAIR=1, FAIR_EXTRA).
Per method: haplotype QVs > 33 of the scored ones, even and odd halves (as 33-fair-tables.py), sample-regions with the same pair as
cosigt.fair, NO_CALL rows, and against graph.fair and graph.wfmash: sample-regions where the method has more / fewer QVs > 33
(and the QV difference), and sample-regions where the method calls GRCh38 (a pred name that starts with grch38#).
Usage: 47-variants-compare.py SCORE.tsv REGIONS.txt METHOD...   (REGIONS.txt = cosigt-mode/regions.txt, for the halves)"""
import csv, sys
score, regf, methods = sys.argv[1], sys.argv[2], sys.argv[3:]
half = {r.strip(): i % 2 for i, r in enumerate(open(regf))}
rows = [r for r in csv.DictReader(open(score), delimiter='\t') if not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta']
by = {(r['method'], r['sample'], r['region']): r for r in rows}
nh = lambda r: sum(q not in ('NA', '', 'None') and float(q) > 33 for q in (r['QV_1'], r['QV_2']))
pair = lambda r: sorted([r['pred_1'], r['pred_2']]) if r['status'] == 'ok' else None
grc = lambda r: r['status'] == 'ok' and any(p.startswith('grch38#') for p in (r['pred_1'], r['pred_2']))
keys = sorted((s, g) for m, s, g in by if m == 'cosigt.fair')
print('method\tsample_regions\tno_call\thigh_qv\teven\todd\tsame_pair_cosigt.fair\tcalls_grch38\tvs_graph.fair_more\tvs_graph.fair_fewer\tvs_graph.fair_net\tvs_graph.wfmash_more\tvs_graph.wfmash_fewer\tvs_graph.wfmash_net')
for m in methods:
    x = [by[m, s, g] for s, g in keys if (m, s, g) in by]
    h = [0, 0]
    for r in x: h[half[r['region']]] += nh(r)
    o = [len(x), sum(r['status'] != 'ok' for r in x), sum(nh(r) for r in x), h[0], h[1],
         sum(pair(r) is not None and pair(r) == pair(by['cosigt.fair', r['sample'], r['region']]) for r in x), sum(grc(r) for r in x)]
    for c in ('graph.fair', 'graph.wfmash'):
        d = [nh(r) - nh(by[c, r['sample'], r['region']]) for r in x]
        o += [sum(v > 0 for v in d), sum(v < 0 for v in d), sum(d)]
    print(m + '\t' + '\t'.join(map(str, o)))
