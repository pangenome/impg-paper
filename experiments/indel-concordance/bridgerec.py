#!/usr/bin/env python3
"""Which PAF records make the bridge nodes of a graph. A bridge node (as bridges.py) has steps whose S288C positions (the position
of the path's last step on a node S288C visits once) lie more than MIN bp apart. A step is fresh if its path walked at most MIN bp
since that S288C node (S288C's own steps are always fresh). An edge joins two steps of different paths when a record of the PAF given
to seqwish aligns them directly: its CIGAR puts the first query base of one step in a match run (=, M) of at least MINMATCH bp
(seqwish --min-match-len) that lands inside the other step. A jump edge joins two fresh steps more than MIN bp apart: its records
make the bridge. Records join the class table of pafclass.py.
Usage: bridgerec.py GFA REFPATH MIN PAF CLASSES.tsv WSTART WEND MINMATCH OUTPREFIX
Writes OUTPREFIX.nodes.tsv (one row per bridge node) and OUTPREFIX.records.tsv (one row per record that links a far step pair)."""
import sys, collections, bisect, re
gfa, refname, mn, paf, cls, ws, we, mm, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5], int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]), sys.argv[9]
seg, paths = {}, {}
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); seg[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'P': a = l.split('\t'); paths[a[1]] = [s[:-1] for s in a[2].split(',')]
pos = collections.defaultdict(list); o = 0
for n in paths[refname]: pos[n].append(o + 1); o += seg[n]
uniq = {n: p[0] for n, p in pos.items() if len(p) == 1}
steps = collections.defaultdict(list)  # node -> (S288C position, path, offset of the step in its own sequence, fresh)
for name, st in paths.items():
    lp, lo, off = None, 0, 0
    for n in st:
        if n in uniq: lp, lo = uniq[n], off
        if name == refname: steps[n].append((off + 1, name, off, True))
        elif lp is not None: steps[n].append((lp, name, off, off - lo <= mn))
        off += seg[n]
recs = collections.defaultdict(list)  # (query, target) -> records
for l in open(paf):
    a = l.rstrip('\n').split('\t'); cg = next(x[5:] for x in a[12:] if x.startswith('cg:Z:'))
    ops, qo, to = [], 0, 0  # aligned blocks: (query offset, target offset, length) for = and M
    for ln, op in re.findall(r'(\d+)([=XMID])', cg):
        ln = int(ln)
        if op in '=M' and ln >= mm: ops.append((qo, to, ln))
        if op in '=XMI': qo += ln
        if op in '=XMD': to += ln
    recs[(a[0], a[5])].append(dict(key=(a[0], int(a[2]), int(a[3]), a[5], int(a[7]), int(a[8]), a[4]), qs=int(a[2]), qe=int(a[3]), ts=int(a[7]), te=int(a[8]), s=a[4], ops=ops, qstarts=[x[0] for x in ops]))
def links(r, pq, pt, L):  # does r match query base pq to a target base in [pt, pt + L)?
    if not r['qs'] <= pq < r['qe']: return False
    d = pq - r['qs']; i = bisect.bisect_right(r['qstarts'], d) - 1
    if i < 0: return False
    qo, to, ln = r['ops'][i]
    if d >= qo + ln: return False
    t = r['ts'] + to + d - qo if r['s'] == '+' else r['te'] - 1 - (to + d - qo)
    return pt <= t < pt + L
C = {}
hdr = None
for l in open(cls):
    a = l.rstrip('\n').split('\t')
    if hdr is None: hdr = a; continue
    C[(a[0], int(a[1]), int(a[2]), a[3], int(a[4]), int(a[5]), a[6])] = dict(zip(hdr, a))
nrows, rec_nodes, rec_win = [], collections.Counter(), collections.Counter()
for n, v in steps.items():
    ps = [x[0] for x in v]; a, b = min(ps), max(ps)
    if b - a <= mn: continue
    win = ws <= a <= we or ws <= b <= we
    fr = [x[0] for x in v if x[3]]; fspan = max(fr) - min(fr) if fr else 0
    edges, jumps, keys = 0, 0, set()
    for i in range(len(v)):
        for j in range(i + 1, len(v)):
            (pi, ni, oi, fi), (pj, nj, oj, fj) = v[i], v[j]
            if ni == nj: continue
            hit = [r['key'] for r in recs.get((ni, nj), []) if links(r, oi, oj, seg[n])] + [r['key'] for r in recs.get((nj, ni), []) if links(r, oj, oi, seg[n])]
            if not hit: continue
            edges += 1
            if fi and fj and abs(pi - pj) > mn: jumps += 1; keys.update(hit)
    for k in keys: rec_nodes[k] += 1; rec_win[k] += win
    nrows.append((n, seg[n], len(v), a, b, b - a, fspan, int(win), edges, jumps, len(keys), ';'.join(f'{k[0]}:{k[1]}-{k[2]}{k[6]}{k[3]}:{k[4]}-{k[5]}' for k in sorted(keys))))
with open(out + '.nodes.tsv', 'w') as f:
    print('node\tbp\tsteps\tmin_pos\tmax_pos\tspan\tfresh_span\tin_window\tedges\tjump_edges\trecords\trecord_list', file=f)
    for r in sorted(nrows, key=lambda r: r[3]): print('\t'.join(map(str, r)), file=f)
with open(out + '.records.tsv', 'w') as f:
    print('\t'.join(hdr + ['bridge_nodes', 'window_bridge_nodes']), file=f)
    for k in sorted(rec_nodes, key=lambda k: -rec_nodes[k]):
        c = C.get(k)
        if c is None: sys.exit(f'record {k} not in {cls}')
        print('\t'.join([c[h] for h in hdr] + [str(rec_nodes[k]), str(rec_win[k])]), file=f)
for w in (0, 1):
    rs = [r for r in nrows if r[7] >= w]
    print(f"{'window' if w else 'all'}: {len(rs)} bridge nodes, {sum(r[6] > mn for r in rs)} with fresh span > {mn}, {sum(r[9] > 0 for r in rs)} with a jump edge", file=sys.stderr)
print(f'{len(rec_nodes)} records make jump edges ({sum(1 for k in rec_win if rec_win[k])} for window nodes)', file=sys.stderr)
for w in (0, 1):
    cc = collections.Counter(C[k]['class'] for k in rec_nodes if (rec_win[k] > 0) >= w)
    print(('window' if w else 'all') + ' records by class: ' + ', '.join(f'{k} {v}' for k, v in cc.most_common()), file=sys.stderr)
