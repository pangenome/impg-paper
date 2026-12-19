#!/usr/bin/env python3
"""Class of every alignment record of a raw PAF and the sweepga filter step that keeps or drops it.
Per sequence pair (query, target) the main chain is built greedily from the longest record down on the pair's main strand (most
aligned bp): a record joins if its query and target order agree with every chain record and it overlaps none of them by more
than half of the shorter one on either axis. Classes: self (query = target), chain (piece of the main alignment), near (main strand,
not chain, diagonal within MAXDEV bp of the chain diagonal at its position), off (main strand, diagonal more than MAXDEV away),
inv_near / inv_off (other strand, centre within MAXDEV of / farther from the chain diagonal), nochain (pair whose longest record
is shorter than MINCHAIN bp). Steps: plane = in the plane-sweep-only PAF (--scaffold-jump 0), final = in the default PAF.
Usage: pafclass.py RAW.paf PLANE.paf FINAL.paf MAXDEV MINCHAIN > records.tsv"""
import sys, collections, bisect
raw, plane, final = sys.argv[1:4]; maxdev, minchain = int(sys.argv[4]), int(sys.argv[5])
def key(a): return (a[0], int(a[2]), int(a[3]), a[5], int(a[7]), int(a[8]), a[4])
def keys(f): return collections.Counter(key(l.split('\t')) for l in open(f))
P, F = keys(plane), keys(final)
recs = []
for l in open(raw):
    a = l.split('\t'); k = key(a)
    recs.append(dict(k=k, q=a[0], qs=k[1], qe=k[2], t=a[5], ts=k[4], te=k[5], s=a[4], m=int(a[9]), bl=int(a[10])))
def diag(r): return (r['ts'] + r['te']) / 2 - (r['qs'] + r['qe']) / 2 if r['s'] == '+' else (r['ts'] + r['te']) / 2 + (r['qs'] + r['qe']) / 2
def ov(a0, a1, b0, b1): return max(0, min(a1, b1) - max(a0, b0))
pairs = collections.defaultdict(list)
for r in recs: pairs[(r['q'], r['t'])].append(r)
for (q, t), rs in pairs.items():
    for i, r in enumerate(sorted(rs, key=lambda r: (-(r['qe'] - r['qs']), r['qs'], r['ts']))): r['rank'] = i + 1
    if q == t:
        for r in rs: r['cls'] = 'self'
        continue
    bp = collections.Counter(); [bp.update({r['s']: r['qe'] - r['qs']}) for r in rs]
    ms = bp.most_common(1)[0][0]; L = max(r['qe'] - r['qs'] for r in rs)
    if L < minchain:
        for r in rs: r['cls'] = 'nochain'
        continue
    chain = []
    for r in sorted((r for r in rs if r['s'] == ms), key=lambda r: (-(r['qe'] - r['qs']), r['qs'], r['ts'])):
        qm, tm = (r['qs'] + r['qe']) / 2, (r['ts'] + r['te']) / 2; okay = True
        for c in chain:
            dq, dt = qm - (c['qs'] + c['qe']) / 2, tm - (c['ts'] + c['te']) / 2
            if (dq > 0) != ((dt > 0) == (ms == '+')) or dq == 0: okay = False; break
            if ov(r['qs'], r['qe'], c['qs'], c['qe']) > 0.5 * min(r['qe'] - r['qs'], c['qe'] - c['qs']): okay = False; break
            if ov(r['ts'], r['te'], c['ts'], c['te']) > 0.5 * min(r['te'] - r['ts'], c['te'] - c['ts']): okay = False; break
        if okay: chain.append(r); r['cls'] = 'chain'
    chain.sort(key=lambda c: c['qs']); cq = [(c['qs'] + c['qe']) / 2 for c in chain]
    for i, c in enumerate(chain):  # gap (negative = overlap) to the next chain piece, on query and target
        c['ci'] = i
        if i + 1 < len(chain):
            n = chain[i + 1]; c['qgap'] = n['qs'] - c['qe']; c['tgap'] = (n['ts'] - c['te']) if ms == '+' else (c['ts'] - n['te'])
    for r in rs:
        if r.get('cls') == 'chain': continue
        # chain diagonal at the record's query centre: the nearest chain piece's diagonal
        qm = (r['qs'] + r['qe']) / 2; i = bisect.bisect_left(cq, qm)
        near = min((chain[j] for j in (i - 1, i) if 0 <= j < len(chain)), key=lambda c: abs((c['qs'] + c['qe']) / 2 - qm))
        if r['s'] == ms: d = abs(diag(r) - diag(near)); r['cls'] = 'near' if d <= maxdev else 'off'
        else:  # other strand: distance of the record centre from the chain diagonal t = q + offset (forward chain) or t = offset - q
            tm = (r['ts'] + r['te']) / 2; d = abs(tm - (qm + diag(near)) if ms == '+' else tm - (diag(near) - qm))
            r['cls'] = 'inv_near' if d <= maxdev else 'inv_off'
        r['dev'] = int(d); r['qovchain'] = max(ov(r['qs'], r['qe'], c['qs'], c['qe']) for c in chain)
print('query\tqs\tqe\ttarget\tts\tte\tstrand\tqlen\tidentity\tclass\trank_in_pair\tpair_records\tdev\tq_overlap_chain\tnext_qgap\tnext_tgap\tplane\tfinal')
for r in recs:
    print('\t'.join(map(str, [r['q'], r['qs'], r['qe'], r['t'], r['ts'], r['te'], r['s'], r['qe'] - r['qs'], f"{r['m'] / max(r['bl'], 1):.4f}",
        r['cls'], r.get('rank', ''), len(pairs[(r['q'], r['t'])]), r.get('dev', ''), r.get('qovchain', ''), r.get('qgap', ''), r.get('tgap', ''),
        int(r['k'] in P), int(r['k'] in F)])))
c = collections.Counter((r['cls'], r['k'] in P, r['k'] in F) for r in recs)
for k in sorted(c): print(f'class {k[0]} plane {int(k[1])} final {int(k[2])}: {c[k]}', file=sys.stderr)
