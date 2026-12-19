#!/usr/bin/env python3
# pafchainer input from a sweepga PAF: replace sweepga's ch:Z:chain_N (one id per sequence pair and strand) with wfmash's ch:Z:ID.LEN.POS,
# one chain per run of colinear pieces of a (query, target, strand): each piece starts after the last one on both sequences, overlaps it by at most
# MAXOV bp and is at most MAXGAP bp away on each sequence, and (if MAXINDEL is given) the 2 gaps differ by at most MAXINDEL bp. Every other record becomes a chain of 1 (pafchainer drops records without a valid ch:Z).
# Usage: 60-paf-chain-tags.py IN.paf MAXOV MAXGAP [MAXINDEL] > OUT.paf
import sys, collections, time
p, MAXOV, MAXGAP = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); MAXINDEL = int(sys.argv[4]) if len(sys.argv) > 4 else None
def log(m): print(f"[{time.strftime('%FT%T%z')}] 60-paf-chain-tags: {m}", file=sys.stderr, flush=True)
log(f'input {p}, max overlap {MAXOV} bp, max gap {MAXGAP} bp, max gap difference {MAXINDEL} bp')
recs = [l.rstrip('\n').split('\t') for l in open(p)]
grp = collections.defaultdict(list)
for i, f in enumerate(recs): grp[f[0], f[5], f[4]].append(i)
chains = []   # lists of record indices in query order
for (q, t, st), ix in grp.items():
    ix.sort(key=lambda i: (int(recs[i][2]), int(recs[i][3])))
    open_ = []
    for i in ix:
        qs, qe, ts, te = (int(recs[i][k]) for k in (2, 3, 7, 8)); best = None
        for c in open_:
            L = recs[c[-1]]; lqs, lqe, lts, lte = int(L[2]), int(L[3]), int(L[7]), int(L[8])
            if st == '+': ok = ts > lts and te > lte; dt = ts - lte
            else: ok = te < lte and ts < lts; dt = lts - te
            dq = qs - lqe
            if qs > lqs and qe > lqe and ok and -MAXOV <= dq <= MAXGAP and -MAXOV <= dt <= MAXGAP and (MAXINDEL is None or abs(dq - dt) <= MAXINDEL):
                d = abs(dq - dt)
                if best is None or d < best[0]: best = (d, c)
        if best: best[1].append(i)
        else: open_.append([i])
    chains += open_
for cid, c in enumerate(chains, 1):
    for pos, i in enumerate(c, 1):
        recs[i] = [x for x in recs[i] if not x.startswith('ch:Z:')] + [f'ch:Z:{cid}.{len(c)}.{pos}']
n = collections.Counter(min(len(c), 5) for c in chains)
log(f'{len(recs)} records in {len(grp)} (query, target, strand) groups -> {len(chains)} chains; chains by size (5 = 5+): {dict(sorted(n.items()))}; records in chains of 2+: {sum(len(c) for c in chains if len(c) > 1)}')
sys.stdout.write(''.join('\t'.join(f) + '\n' for f in recs))
