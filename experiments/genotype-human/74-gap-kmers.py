#!/usr/bin/env python3
"""Are the gaps that pafchainer closed homologous? Per junction of 73-gap-identity.py output with both gaps >= 11 bp: the share of query-gap
11-mers found in the target gap in the record's orientation (same) and in the other orientation (revcomp). Usage: 74-gap-kmers.py FASTA GAPID.tsv
> TSV (stderr: junctions by share)"""
import sys
fa, gp = sys.argv[1:3]
seq, n = {}, None
for l in open(fa):
    if l[0] == '>': n = l[1:].split()[0]; seq[n] = []
    else: seq[n].append(l.strip().upper())
seq = {k: ''.join(v) for k, v in seq.items()}
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
K = 11
def share(a, b):
    kb = {b[i:i + K] for i in range(len(b) - K + 1)}
    return sum(a[i:i + K] in kb for i in range(len(a) - K + 1)) / (len(a) - K + 1)
print('query\ttarget\tstrand\tgap_query_start\tquery_gap\ttarget_gap\tidentity\tshared_same\tshared_revcomp')
cnt = {'same >= 0.2': 0, 'revcomp >= 0.2 only': 0, 'both < 0.2': 0}
for l in list(open(gp))[1:]:
    c = l.rstrip('\n').split('\t'); q, t, st = c[0], c[1], c[2]; qs, qe, ts, te, dq, dt = map(int, c[3:9])
    if dq < K or dt < K: continue
    qg = seq[q][qs:qe]; tg = seq[t][ts:te]; tg = rc(tg) if st == '-' else tg
    s1, s2 = share(qg, tg), share(qg, rc(tg))
    cnt['same >= 0.2' if s1 >= 0.2 else 'revcomp >= 0.2 only' if s2 >= 0.2 else 'both < 0.2'] += 1
    print(f'{q}\t{t}\t{st}\t{qs}\t{dq}\t{dt}\t{c[13]}\t{s1:.3f}\t{s2:.3f}')
print(f'junctions with both gaps >= {K} bp: {sum(cnt.values())}; ' + ', '.join(f'{k}: {v}' for k, v in cnt.items()), file=sys.stderr)
