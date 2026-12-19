#!/usr/bin/env python3
"""Does a PAF carry each SyRI INV call? For a call between A [a0, a1) and B [b0, b1): records between A and B (either as query) whose
two intervals overlap the call on both sequences; bp of the A interval covered by reverse-strand records (rev_bp) and by forward ones
(fwd_bp), the number of records of the pair anywhere (pair_records), and the graph state of the call (invgraph.py TSV).
Usage: pafcall.py PAF truth.tsv invgraph.tsv > calls.tsv  (stderr: counts per state and PAF status)"""
import sys, collections
paf, truth, ig = sys.argv[1:4]
R = collections.defaultdict(list); n = collections.Counter()
for l in open(paf):
    a = l.split('\t'); q, t = a[0], a[5]
    r = (int(a[2]), int(a[3]), int(a[7]), int(a[8]), a[4])
    R[(q, t)].append(r); R[(t, q)].append((r[2], r[3], r[0], r[1], r[4])); n[(q, t)] += 1; n[(t, q)] += 1
state = {l.split('\t')[1]: l.rstrip('\n').split('\t')[11] for i, l in enumerate(open(ig)) if i}
def cover(iv):
    iv.sort(); c = e = 0
    for s, x in iv:
        s = max(s, e)
        if x > s: c += x - s; e = x
    return c
c = collections.Counter()
print('id\tseq_a\tstart_a\tend_a\tseq_b\tstart_b\tend_b\tlen_a\trev_bp\tfwd_bp\tpair_records\tpaf\tgraph_state')
for i, l in enumerate(open(truth)):
    t = l.rstrip('\n').split('\t')
    if i == 0 or t[1] != 'INV': continue
    A, a0, a1, B, b0, b1 = t[2], int(t[3]), int(t[4]), t[5], int(t[6]), int(t[7])
    rv, fw = [], []
    for qs, qe, ts, te, s in R.get((A, B), ()):
        if qs < a1 and qe > a0 and ts < b1 and te > b0: (rv if s == '-' else fw).append((max(qs, a0), min(qe, a1)))
    rb, fb = cover(rv), cover(fw)
    st = 'reverse' if rb > (a1 - a0) / 2 else 'forward' if fb > (a1 - a0) / 2 else 'partial' if rb + fb else 'none'
    c[(state[t[0]], st)] += 1
    print(f'{t[0]}\t{A}\t{a0}\t{a1}\t{B}\t{b0}\t{b1}\t{a1 - a0}\t{rb}\t{fb}\t{n[(A, B)]}\t{st}\t{state[t[0]]}')
print('pafcall: ' + ', '.join(f'graph {k[0]} / paf {k[1]} {v}' for k, v in sorted(c.items())), file=sys.stderr)
