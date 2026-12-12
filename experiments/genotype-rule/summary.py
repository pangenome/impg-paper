#!/usr/bin/env python3
"""One table of tools and attempts on one region set: per sample, score A both_correct regions / scored regions and bp
fraction (genotype_score.py summary.tsv), and the COSIGT-defined QV ('own' set of cosigt_qv.py: median QVpred, bp fraction
with QVfrac >= 0.8).
Usage: summary.py OUT.tsv NAME=SCORE_DIR:TOOL ...   (SCORE_DIR holds A.TOOL/summary.tsv and B/qv_summary.tsv)"""
import csv, sys
out = sys.argv[1]
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
rows = []
for arg in sys.argv[2:]:
    name, rest = arg.split('=', 1); d, tool = rest.rsplit(':', 1)
    qv = {r['sample']: r for r in rd(f'{d}/B/qv_summary.tsv') if r['tool'] == tool and r['set'] == 'own'}
    for r in rd(f'{d}/A.{tool}/summary.tsv'):
        q = qv.get(r['sample'])
        if q is None: raise SystemExit(f'{d}: no QV row for {tool} {r["sample"]}')
        rows.append(dict(attempt=name, sample=r['sample'], both_correct=r['both_correct'], scored=r['windows_scored'], called=r['windows_called'],
                         A_bp=r['both_correct_bp_fraction'], qv_regions=q['regions'], qv_median=q['median_QV_pred'], qv_frac08=q['bp_frac_QVfrac_ge_0.8']))
with open(out, 'w') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
samples = list(dict.fromkeys(r['sample'] for r in rows)); names = list(dict.fromkeys(r['attempt'] for r in rows))
by = {(r['attempt'], r['sample']): r for r in rows}
print('attempt\t' + '\t'.join(samples))
for n in names:
    print(n + '\t' + '\t'.join(f"{by[n, s]['both_correct']}/{by[n, s]['scored']} {by[n, s]['A_bp']} q{by[n, s]['qv_frac08']}" if (n, s) in by else '-' for s in samples))
