#!/usr/bin/env python3
"""Trim the ends where two PAF records of the same sequence pair overlap on the query or on the target, so that no base of a
pair is aligned twice: records sorted by query start (then target start for the target axis), and the later record loses its
first bases (query axis: from the query start, '+' or '-'; CIGAR ops consumed from the matching end) until it starts after the
earlier record ends, if the overlap is at most MAXOV bp. A record trimmed to nothing is dropped. Prints a summary to stderr.
Usage: paftrim.py IN.paf MAXOV > OUT.paf"""
import sys, re, collections
mx = int(sys.argv[2]); recs = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
def ops(c): return [(int(n), o) for n, o in re.findall(r'(\d+)([=XIDM])', c)]
def trim(r, axis, k):
    """drop bases from the start of axis ('q' or 't') of record r until k bases of that axis are consumed"""
    cg = [i for i, f in enumerate(r) if f.startswith('cg:Z:')][0]; o = ops(r[cg][5:]); qs, qe, ts, te = int(r[2]), int(r[3]), int(r[7]), int(r[8])
    rev = r[4] == '-'
    # CIGAR runs along the target forward and the query in record orientation: the query start of a '-' record is the CIGAR end
    front = not (axis == 'q' and rev)
    if not front: o = o[::-1]
    dq = dt = 0; need = k
    while o and need > 0:
        n, c = o[0]; qa = c in '=XMI'; ta = c in '=XMD'; ax = qa if axis == 'q' else ta
        m = min(n, need) if ax else n
        if ax: need -= m
        dq += m if qa else 0; dt += m if ta else 0
        o[0] = (n - m, c)
        if o[0][0] == 0: o.pop(0)
    while o and o[0][1] in 'ID': n, c = o.pop(0); dq += n if c == 'I' else 0; dt += n if c == 'D' else 0
    if not o: return None
    if not front: o = o[::-1]
    if front: ts += dt; qs, qe = (qs + dq, qe) if not rev else (qs, qe - dq)
    else: te -= dt; qs += dq
    mt = sum(n for n, c in o if c in '=M'); bl = sum(n for n, c in o)
    r = r[:]; r[2], r[3], r[7], r[8], r[9], r[10] = map(str, (qs, qe, ts, te, mt, bl)); r[cg] = 'cg:Z:' + ''.join(f'{n}{c}' for n, c in o)
    return r
by = collections.defaultdict(list)
for r in recs: by[(r[0], r[5])].append(r)
out, ntrim, ndrop, bp, hist = [], 0, 0, 0, collections.Counter()
for k, rs in by.items():
    for axis, s, e in (('q', 2, 3), ('t', 7, 8)):
        rs.sort(key=lambda r: (int(r[s]), int(r[e]))); kept = []
        for r in rs:
            end = max((int(x[e]) for x in kept), default=-1)
            if int(r[s]) < end:
                ov = min(end, int(r[e])) - int(r[s])
                # a record contained in an earlier one is kept as is (a repeat copy, not an end overlap)
                if int(r[e]) > end and 0 < ov <= mx:
                    t2 = trim(r, axis, ov); bp += ov; hist[min(len(str(ov)), 5)] += 1
                    if t2 is None: ndrop += 1; continue
                    r = t2; ntrim += 1
            kept.append(r)
        rs[:] = kept
    out.extend(rs)
for r in out:
    o = ops(next(f for f in r if f.startswith('cg:Z:'))[5:])
    q, t = sum(n for n, c in o if c in '=XMI'), sum(n for n, c in o if c in '=XMD')
    if (q, t) != (int(r[3]) - int(r[2]), int(r[8]) - int(r[7])): sys.exit(f'paftrim: CIGAR does not match coordinates: {r[:12]}')
    print(*r, sep='\t')
print(f'paftrim: {len(recs)} records in, {len(out)} out, {ntrim} trimmed ({bp} bp), {ndrop} dropped; overlaps by digits (1: 1-9 bp, 2: 10-99, ...): {dict(sorted(hist.items()))}', file=sys.stderr)
