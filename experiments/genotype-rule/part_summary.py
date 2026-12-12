#!/usr/bin/env python3
"""Partition holdout table: per sample and tool, score A on the regions of four.bed that COSIGT can type (COSIGT has a
call; 273 of 284 in genotype-cosigt): both_correct regions and both_correct bp / all bp of those regions (the definition
of the genotype-cosigt README table, 0.8102 for #406 on sra.AIS), plus the COSIGT-defined QV ('own' set: regions, median
QVpred, bp fraction with QVfrac >= 0.8).
Usage: part_summary.py FOUR.bed COSIGT_WINDOWS.tsv COSIGT_QV_SUMMARY.tsv OUT.tsv NAME=DIR ...   (DIR from 08-part.sh)"""
import csv, sys
bed, cw, cq, out = sys.argv[1:5]
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
size = {f'S288C#0#{c}:{s}-{e}': int(e) - int(s) for c, s, e in (l.split('\t')[:3] for l in open(bed) if l.strip())}
S = ['sim.2', 'sim.5', 'sim.10', 'sim.30', 'sra.AIS', 'pos.AIS.10', 'pos.AIS.30', 'pos.S288C.10', 'pos.S288C.30']
def status(p): return {(r['sample'], r['window']): r['status'] for r in rd(p) if r['window'] in size}
tools = [('cosigt', status(cw), {r['sample']: r for r in rd(cq) if r['tool'] == 'cosigt' and r['set'] == 'own'})]
for a in sys.argv[5:]:
    n, d = a.split('=', 1)
    tools.append((n, status(f'{d}/A/windows.tsv'), {r['sample']: r for r in rd(f'{d}/B/qv_summary.tsv') if r['tool'] == 'impg' and r['set'] == 'own'}))
cst = tools[0][1]; rows = []
for s in S:
    typable = [w for w in size if (s, w) in cst]
    bp = sum(size[w] for w in typable)
    for n, st, qv in tools:
        bc = [w for w in typable if st.get((s, w)) == 'both_correct']
        q = qv[s]
        rows.append(dict(sample=s, tool=n, regions=len(typable), both_correct=len(bc), both_correct_bp_fraction=f'{sum(size[w] for w in bc) / bp:.4f}',
                         qv_regions=q['regions'], qv_median=q['median_QV_pred'], qv_frac08=q['bp_frac_QVfrac_ge_0.8']))
with open(out, 'w') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
names = [t[0] for t in tools]; by = {(r['sample'], r['tool']): r for r in rows}
print('| sample | ' + ' | '.join(names) + ' |'); print('|' + '---|' * (len(names) + 1))
for s in S: print(f'| {s} | ' + ' | '.join(f"{by[s, n]['both_correct_bp_fraction']} ({by[s, n]['both_correct']}), {by[s, n]['qv_frac08']}" for n in names) + ' |')
