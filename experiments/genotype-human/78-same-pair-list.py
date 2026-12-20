#!/usr/bin/env python3
"""Why impg + sqrt-idf picks the cosigt.fair pair less often (holdout): list every holdout sample-region where the sqrt-idf pair differs
from cosigt.fair, with the cosigt.fair, none and sqrt-idf pairs and QVs. Input for 78-same-pair-rank.sh.
Usage: 78-same-pair-list.py HOLDOUT_SCORE.tsv IDF_HOLDOUT_SCORE.tsv OUT.tsv"""
import csv, sys, time
hs, idf, out = sys.argv[1:4]
def log(m): print(f'[{time.strftime("%FT%T%z")}] 78-same-pair-list: {m}', file=sys.stderr, flush=True)
keep = lambda r: not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta'
by = {}
for f, ms in ((hs, {'cosigt.fair'}), (idf, {f'graph.idf.{t}.{v}' for t in ('impgd', 'impgw') for v in ('none', 'sqrt-idf')})):
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['method'] in ms and keep(r): by[r['method'], r['sample'], r['region']] = r
hold = {s for m, s, g in by if m == 'graph.idf.impgw.none'}
keys = sorted((s, g) for m, s, g in by if m == 'cosigt.fair' and s in hold)
pair = lambda r: ','.join(sorted([r['pred_1'], r['pred_2']]))
qv = lambda r: ','.join(r[k] for k in ('QV_1', 'QV_2'))
n = 0
with open(out, 'w') as o:
    o.write('tool\tregion\tsample\tgene\ttrue\tcosigt_pair\tcosigt_qv\tnone_pair\tnone_qv\tsqrt_pair\tsqrt_qv\n')
    for t in ('impgd', 'impgw'):
        for s, g in keys:
            c, a0, a = by['cosigt.fair', s, g], by[f'graph.idf.{t}.none', s, g], by[f'graph.idf.{t}.sqrt-idf', s, g]
            if pair(a) == pair(c): continue
            o.write('\t'.join([t, g, s, c['gene'], f"{c['true_1']},{c['true_2']}", pair(c), qv(c), pair(a0), qv(a0), pair(a), qv(a)]) + '\n'); n += 1
log(f'{len(keys)} holdout sample-regions, {n} tool x sample-region rows with a sqrt-idf pair different from cosigt.fair -> {out}')
