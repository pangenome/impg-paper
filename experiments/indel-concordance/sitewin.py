#!/usr/bin/env python3
"""Per VCF: records, top-level (LV=0, or every record if no LV tag) count and largest REF, and the records overlapping a window.
Usage: sitewin.py START END VCF... (1-based inclusive window). Output TSV on stdout."""
import re, sys

a, b = int(sys.argv[1]), int(sys.argv[2])
print('vcf\trecords\tlv0\tlv0_max_ref\tlv0_max_pos\tlv0_max_alts\tlv0_max_alt_len\twin_records\twin_lv0\twin_levels\twin_lv0_sites')
for f in sys.argv[3:]:
    n = top = 0; best = (0, 0, 0, 0); win = [];
    for l in open(f):
        if l[0] == '#': continue
        c = l.split('\t', 9); pos, ref, alts = int(c[1]), len(c[3]), c[4].split(',')
        m = re.search(r'(?:^|;)LV=(\d+)', c[7]); lv = int(m.group(1)) if m else 0
        n += 1
        if lv == 0:
            top += 1
            if ref > best[0]: best = (ref, pos, len(alts), max(map(len, alts)))
        if pos <= b and pos + ref - 1 >= a: win.append((pos, ref, lv, len(alts), max(map(len, alts))))
    w0 = [x for x in win if x[2] == 0]
    sites = ';'.join(f'{p}+{r}bp/{k}alt/maxalt{ml}' for p, r, _, k, ml in sorted(w0, key=lambda x: -x[1])[:3])
    levels = ','.join(f'LV{v}:{sum(1 for x in win if x[2] == v)}' for v in sorted({x[2] for x in win}))
    print(f'{f.split("/")[-1]}\t{n}\t{top}\t{best[0]}\t{best[1]}\t{best[2]}\t{best[3]}\t{len(win)}\t{len(w0)}\t{levels}\t{sites}')
    print(f'{f}: {n} records, {top} top-level, largest top-level REF {best[0]} bp at {best[1]}', file=sys.stderr)
