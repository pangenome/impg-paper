#!/usr/bin/env python3
"""Locityper calls of one person in the calls format that 07-score.py reads (FAIR_EXTRA METHOD=syng:DIR/SUFFIX).
Source: a genotype directory of 100-locityper.sh (loci/REGION/res.json.gz) or COSIGT's published table (its Locityper calls).
Usage: 101-locityper-calls.py GT_DIR|PUBLISHED.tsv.gz SAMPLE OUT_DIR SUFFIX   -> OUT_DIR/CHR/SAMPLE.SUFFIX.calls.tsv"""
import csv, glob, gzip, json, os, sys
src, s, out, suf = sys.argv[1:]
if os.path.isdir(src): calls = {f.split('/')[-2]: json.load(gzip.open(f, 'rt')).get('genotype') for f in glob.glob(f'{src}/loci/*/res.json.gz')}
else: calls = {r['region']: ','.join((r['hap_1_pred_locityper'], r['hap_2_pred_locityper'])) for r in csv.DictReader(gzip.open(src, 'rt'), delimiter='\t') if r['sample'] == s}
by = {}
for k, g in calls.items():
    c, a, b = k.rsplit('_', 2); ok = bool(g) and 'NA' not in g.split(',')
    by.setdefault(c, []).append((int(a), int(b), 'PASS' if ok else 'NO_CALL', g if ok else 'NA'))
for c, rows in by.items():
    os.makedirs(f'{out}/{c}', exist_ok=True)
    with open(f'{out}/{c}/{s}.{suf}.calls.tsv', 'w') as o:
        o.write('#rank\tstart\tend\tstatus\tregions\n'); o.writelines(f'1\t{a}\t{b}\t{st}\t{g}\n' for a, b, st, g in sorted(rows))
print(f'{s} {suf}: {len(calls)} regions, {sum(r[2] != "PASS" for v in by.values() for r in v)} without a call', file=sys.stderr)
