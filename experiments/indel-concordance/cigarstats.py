#!/usr/bin/env python3
"""CIGAR statistics of PAF files with cg:Z: tags, all records and the records with REF_PATH.
Usage: cigarstats.py REF_PATH NAME=PAF [NAME=PAF ...]
identity = matches / (matches + mismatches + inserted + deleted bases);
gap-pair indel = an I or D operation with an operation of the opposite kind within W=10 alignment columns of it."""
import sys, re
refp, W = sys.argv[1], 10
print('cigar\trecords\tsubset\tmatches\tmismatches\tindels\tindel_bp\tindels_1bp\tgap_pair_indels\tgap_pair_1bp\tidentity')
for arg in sys.argv[2:]:
    name, paf = arg.split('=', 1)
    st = {s: [0] * 8 for s in ('all', 'with_ref')}
    for l in open(paf):
        f = l.rstrip('\n').split('\t')
        ops = [(int(n), o) for n, o in re.findall(r'(\d+)([=XID])', next(x[5:] for x in f[12:] if x.startswith('cg:Z:')))]
        col, ind = 0, []
        for n, o in ops:
            if o in 'ID': ind.append((col, col + n, o, n))
            col += n
        gp = [any(j != i and ind[j][2] != o and ind[j][0] - e <= W and s - ind[j][1] <= W for j in range(max(0, i - W), min(len(ind), i + W + 1)))
              for i, (s, e, o, n) in enumerate(ind)]
        v = [1, sum(n for n, o in ops if o == '='), sum(n for n, o in ops if o == 'X'), len(ind), sum(x[3] for x in ind),
             sum(x[3] == 1 for x in ind), sum(gp), sum(g and x[3] == 1 for g, x in zip(gp, ind))]
        for s in ('all',) + (('with_ref',) if refp in (f[0], f[5]) else ()):
            st[s] = [a + b for a, b in zip(st[s], v)]
    for s, v in st.items():
        print(f'{name}\t{v[0]}\t{s}\t' + '\t'.join(map(str, v[1:])) + f'\t{v[1] / (v[1] + v[2] + v[4]):.5f}')
