#!/usr/bin/env python3
"""PAF records that touch a site: (rev) every reverse record with a side on one of SAMPLES inside its own [S0, S1], any partner;
(ref) every record with a side on REFPATH that overlaps one of the reference windows W (start-end, comma separated).
Identity = matches / block length (PAF columns 10 and 11). Usage: pafsite.py PAF REFPATH SAMPLES S0 S1 W > records.tsv"""
import sys
paf, ref, samples, s0, s1, wins = sys.argv[1], sys.argv[2], sys.argv[3].split(','), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
W = [tuple(map(int, w.split('-'))) for w in wins.split(',')]
print('set\tquery\tq_start\tq_end\tstrand\ttarget\tt_start\tt_end\taln_len\tidentity')
for l in open(paf):
    a = l.rstrip('\n').split('\t'); q, qs, qe, st, t, ts, te = a[0], int(a[2]), int(a[3]), a[4], a[5], int(a[7]), int(a[8])
    row = [q, qs, qe, st, t, ts, te, a[10], f'{int(a[9]) / int(a[10]):.3f}']
    sides = [(q, qs, qe), (t, ts, te)]
    if st == '-' and any(n.split('#')[0] in samples and s < s1 and e > s0 for n, s, e in sides): print('rev', *row, sep='\t')
    if any(n == ref and any(s < we and e > ws for ws, we in W) for n, s, e in sides): print('ref', *row, sep='\t')
