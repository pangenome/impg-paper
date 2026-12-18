#!/usr/bin/env python3
"""Per VCF: ALT alleles typed as region_summary.py does (snv 1 vs 1 bp, indel one side 1 bp, other), over all records and over
top-level records (LV=0, or every record without LV), plus records and largest top-level REF. Usage: vcftypes.py VCF..."""
import collections, re, sys
print('vcf\trecords\ttop\ttop_max_ref\tall_snv\tall_indel\tall_other\ttop_snv\ttop_indel\ttop_other')
for f in sys.argv[1:]:
    a, t = collections.Counter(), collections.Counter(); n = top = mx = 0
    for l in open(f):
        if l[0] == '#': continue
        c = l.split('\t', 9); n += 1
        m = re.search(r'(?:^|;)LV=(\d+)', c[7]); lv0 = not m or m.group(1) == '0'
        if lv0: top += 1; mx = max(mx, len(c[3]))
        for alt in c[4].split(','):
            k = 'snv' if len(c[3]) == len(alt) == 1 else 'indel' if (len(c[3]) == 1 or len(alt) == 1) else 'other'
            a[k] += 1
            if lv0: t[k] += 1
    print('\t'.join(map(str, [f, n, top, mx, a['snv'], a['indel'], a['other'], t['snv'], t['indel'], t['other']])))
