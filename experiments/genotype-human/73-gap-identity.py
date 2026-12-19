#!/usr/bin/env python3
"""How pafchainer aligned each gap it closed: for every junction of a chain in TAGGED.paf (60-paf-chain-tags.py) with a query gap > 0, the
=, X, I, D bp of the merged record of CHAINED.paf inside the query gap, and identity = / (= + X + I + D). PAF cg convention: target forward,
on '-' the query runs from query end down. Usage: 73-gap-identity.py TAGGED.paf CHAINED.paf > TSV (stderr: summary by gap difference)"""
import sys, re, collections
tg, chp = sys.argv[1:3]
ch = collections.defaultdict(list)
for l in open(tg):
    c = l.rstrip('\n').split('\t'); t = [x for x in c[12:] if x.startswith('ch:Z:')][0][5:].split('.')
    if int(t[1]) > 1: ch[t[0]].append((int(t[2]), c[0], c[5], c[4], int(c[2]), int(c[3]), int(c[7]), int(c[8])))
merged = collections.defaultdict(list)
for l in open(chp):
    c = l.rstrip('\n').split('\t')
    merged[c[0], c[5], c[4]].append((int(c[2]), int(c[3]), [(int(k), o) for k, o in re.findall(r'(\d+)([=XID])', [x for x in c[12:] if x.startswith('cg:Z:')][0][5:])]))
def window(rec, st, a, b):
    qs, qe, ops = rec; cnt = dict.fromkeys('=XID', 0); q = qe if st == '-' else qs
    for k, o in ops:
        if o in '=XI':
            lo, hi = (q - k, q) if st == '-' else (q, q + k)
            cnt[o] += max(0, min(hi, b) - max(lo, a)); q = lo if st == '-' else hi
        elif a <= q <= b: cnt['D'] += k
    return cnt
print('query\ttarget\tstrand\tgap_query_start\tgap_query_end\tgap_target_start\tgap_target_end\tquery_gap\ttarget_gap\tmatch\tmismatch\tins\tdel\tidentity')
summ = collections.defaultdict(list)
for k, v in ch.items():
    v.sort()
    for a, b in zip(v, v[1:]):
        _, q, t, st = a[:4]; dq = b[4] - a[5]; dt = (b[6] - a[7]) if st == '+' else (a[6] - b[7])
        if dq <= 0: continue
        rec = [r for r in merged[q, t, st] if r[0] == v[0][4] and r[1] == v[-1][5]]   # the record merged from this chain
        if len(rec) != 1: raise SystemExit(f'{len(rec)} merged records cover {q} {t} {st} {a[5]}-{b[4]}')
        c = window(rec[0], st, a[5], b[4]); al = sum(c.values()); idn = c['='] / al if al else 0
        ts, te = (a[7], b[6]) if st == '+' else (b[7], a[6])
        print(f"{q}\t{t}\t{st}\t{a[5]}\t{b[4]}\t{ts}\t{te}\t{dq}\t{dt}\t{c['=']}\t{c['X']}\t{c['I']}\t{c['D']}\t{idn:.3f}")
        summ['<=250' if abs(dq - dt) <= 250 else '251-2000' if abs(dq - dt) <= 2000 else '>2000'].append(idn)
for k in ('<=250', '251-2000', '>2000'):
    x = sorted(summ[k])
    if x: print(f'gap difference {k} bp: {len(x)} junctions, median identity {x[len(x) // 2]:.3f}, identity < 0.5: {sum(i < 0.5 for i in x)}', file=sys.stderr)
