#!/usr/bin/env python3
"""What makes one LV=0 site long? Per path, inside a reference window: steps on reference nodes, steps on reference nodes in
the opposite orientation (inversion), jumps between consecutive reference-anchored steps (non-collinear path), longest run off
the reference (insertion), and the bp each traversal from boundary node A to B spans. Also the reference's own node revisits.
Usage: sitepaths.py GFA REFPATH START END A B JUMP   (window 1-based inclusive; A, B boundary node ids; JUMP min jump bp).
Output TSV on stdout (one row per path), summary on stderr."""
import sys, collections, time
gfa, refname = sys.argv[1], sys.argv[2]
ws, we, A, B, J = map(int, sys.argv[3:8])
def log(m): print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
seglen, paths = {}, {}
for l in open(gfa):
    if l[0] == 'S':
        a = l.split('\t', 3); seglen[int(a[1])] = len(a[2].rstrip('\n'))
    elif l[0] == 'P':
        a = l.split('\t'); paths[a[1]] = [(int(s[:-1]), s[-1]) for s in a[2].split(',')]
log(f"{gfa}: {len(seglen)} nodes, {len(paths)} paths; window {ws}-{we}, boundary {A} {B}, jump {J} bp")
ref = paths[refname]; off = 0; rpos = collections.defaultdict(list); rori = {}
for n, o in ref:
    rpos[n].append(off + 1); rori.setdefault(n, o); off += seglen[n]
inwin = lambda p: ws <= p <= we
vis = collections.Counter({n: len(p) for n, p in rpos.items() if any(inwin(x) for x in p)})
top = vis.most_common(5)
log(f"ref {refname}: {off} bp; in window {len(vis)} nodes, {sum(1 for v in vis.values() if v > 1)} visited more than once, "
    f"max visits {top[0][1]} ({', '.join(f'{n}:{c}x{seglen[n]}bp' for n, c in top)})")
uniq = {n: p[0] for n, p in rpos.items() if len(p) == 1}  # reference nodes with one reference position
print('path\tlen\tfirst_ref_pos\tlast_ref_pos\tsteps_in_win\tinv_bp_in_win\tjumps\tmax_jump\toffref_max_bp\tA_visits\tB_visits\tA_to_B_bp\tmax_node_visits\tjump_list')
for name, st in paths.items():
    L = sum(seglen[n] for n, _ in st); prev = None; pos = 0; nwin = inv = jumps = mj = offmax = run = 0; jl = []; anch = []
    av = [i for i, (n, _) in enumerate(st) if n == A]; bv = [i for i, (n, _) in enumerate(st) if n == B]
    cum = [0]
    for n, _ in st: cum.append(cum[-1] + seglen[n])
    win_started = False
    for i, (n, o) in enumerate(st):
        p = uniq.get(n)
        if p is not None:
            if inwin(p):
                nwin += 1; win_started = True
                if o != rori[n]: inv += seglen[n]
            if prev is not None and (inwin(p) or inwin(prev)) and abs(p - prev) > J:
                jumps += 1; mj = max(mj, abs(p - prev)); jl.append(f'{prev}->{p}')
            if win_started and run > offmax: offmax = run
            run = 0; prev = p; anch.append(p)
        elif n not in rpos:
            run += seglen[n]
    ab = ','.join(str(abs(cum[b] - cum[a + 1])) for a in av for b in bv if abs(b - a) < 10**6 and
                  min(abs(cum[b] - cum[a + 1]), 10**9) < 400000)
    nv = max(collections.Counter(n for n, _ in st).values())
    print(f'{name}\t{L}\t{anch[0] if anch else "."}\t{anch[-1] if anch else "."}\t{nwin}\t{inv}\t{jumps}\t{mj}\t{offmax}\t{len(av)}\t{len(bv)}\t{ab}\t{nv}\t{";".join(jl) or "."}')
log("end")
