#!/usr/bin/env python3
# Case regions (README "Why the FastGA graph path loses haplotypes"): records, reverse-strand, short and off-diagonal records of PAFs. Usage: 49-paf-records.py PAF...
# alignment records of one region PAF: same sequence, reverse strand, off-diagonal (|qstart - tstart| > 2 kb on +), length, bp
import sys, collections
for p in sys.argv[1:]:
    n = self_ = rev = off = 0; offbp = bp = 0; short = 0; pairs = collections.Counter()
    for l in open(p):
        f = l.split('\t'); q, ql, qs, qe, st, t, tl, ts, te = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8])
        n += 1; bp += qe - qs; pairs[q, t] += 1; short += qe - qs < 1000
        if q == t: self_ += 1
        d = abs(qs - ts) if st == '+' else abs(qs - (tl - te))
        if st == '-': rev += 1
        if d > 2000: off += 1; offbp += qe - qs
    print(f'{p}: {n} records, {bp} aligned bp, {len(pairs)} ordered pairs, same-sequence {self_}, reverse {rev}, < 1 kb {short}, off-diagonal > 2 kb {off} ({offbp} bp, {100*offbp/bp:.1f}% of bp), max records per pair {max(pairs.values())}')
