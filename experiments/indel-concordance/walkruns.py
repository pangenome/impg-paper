#!/usr/bin/env python3
"""Walk of path Q over [Q0, Q1) (0-based) as runs against the reference path: each run is a stretch of Q steps on nodes the
reference steps once, with the same orientation relative to the reference and consecutive reference positions (gap up to GAP bp);
steps on nodes the reference does not step are counted as Q-only bp inside the run. Shows where Q jumps (inversion breakpoints).
Usage: walkruns.py GFA REFPATH Q Q0 Q1 GAP > runs.tsv"""
import sys, collections
gfa, ref, q, q0, q1, gap = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
L, P = {}, {}
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); L[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'P':
        a = l.split('\t')
        if a[1] in (ref, q): P[a[1]] = [(s[:-1], s[-1]) for s in a[2].split(',')]
pos, ro, o = collections.defaultdict(list), {}, 0
for n, x in P[ref]: pos[n].append(o); ro[n] = x; o += L[n]
uniq = {n: p[0] for n, p in pos.items() if len(p) == 1}
print('q_start\tq_end\trel_orient\tref_first\tref_last\tshared_bp\tq_only_bp\tref_multi_bp\tsteps')
runs, off = [], 0
for n, x in P[q]:
    if off >= q1: break
    if off + L[n] > q0:
        if n in uniq:
            rel = '+' if x == ro[n] else '-'; r = uniq[n]
            c = runs[-1] if runs else None
            if c and c['o'] == rel and abs((r if rel == '+' else r + L[n]) - c['last']) <= gap + L[n]:
                c['last'] = r + L[n] if rel == '+' else r; c['sh'] += L[n]; c['e'] = off + L[n]; c['k'] += 1
            else:
                runs.append(dict(s=off, e=off + L[n], o=rel, first=r if rel == '+' else r + L[n], last=r + L[n] if rel == '+' else r, sh=L[n], qo=0, m=0, k=1))
        elif runs:
            runs[-1]['e'] = off + L[n]; runs[-1]['k'] += 1
            runs[-1]['qo' if n not in pos else 'm'] += L[n]
    off += L[n]
for c in runs: print(f"{c['s']}\t{c['e']}\t{c['o']}\t{c['first']}\t{c['last']}\t{c['sh']}\t{c['qo']}\t{c['m']}\t{c['k']}")
