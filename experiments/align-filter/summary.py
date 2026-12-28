"""One row per filter, half and stratum: homologs found (05-place.py), bases that impg query returns, those outside the best minimap2 alignment (05-eval.py) and, on the even chromosomes, those outside every copy of the region too (05-copies.py).
Usage: python3 -I summary.py W"""
import csv, sys
W = sys.argv[1]; rd = lambda n: list(csv.DictReader(open(f'{W}/tables/{n}.tsv'), delimiter='\t'))
m = {(r['setting'], r['half'], r['stratum']): r for r in rd('metrics') if (r['hapset'], r['class'], r['refine']) == ('cer42', 'all', 'off')}
c = {(r['setting'], r['stratum']): r for r in rd('copies')}
print('filter\thalf\tstratum\thomologs\tfound\tfound_pct\treturned_bases\tbases_outside\toutside_pct\tbases_in_no_copy\tin_no_copy_pct')
for r in rd('place'):
    if (r['truth'], r['haplotypes']) != ('minimap2 asm20', 'cer42') or r['setting'] == 'paf.d25k': continue
    k = r['setting'], r['half'], r['stratum']; b = int(m[k]['out_bp']); o = b - int(m[k]['overlap_bp'])
    x = o - int(c[k[0], k[2]]['outside_in_copies']) if k[1] == 'holdout' else None
    print(k[0].split('.')[1], *k[1:], r['homologs'], r['found'], f"{100 * int(r['found']) / int(r['homologs']):.2f}", b, o, f'{100 * o / b:.2f}', '' if x is None else x, '' if x is None else f'{100 * x / b:.2f}', sep='\t')
