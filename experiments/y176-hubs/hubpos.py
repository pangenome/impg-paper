#!/usr/bin/env python3
"""Are the hubs of a later stage at the reference positions of the hubs of an earlier stage?
Usage: hubpos.py <earlier gfa> <later gfa> <ref> <min visits> <window bp>
A hub is a node the reference path visits >= min visits times; its positions are the reference offsets of those visits.
Prints, for the later stage, the hub visits whose position lies within window bp of an earlier hub visit."""
import sys, bisect, time
e, l, ref, mv, win = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] hubpos.py: {m}", file=sys.stderr, flush=True)
def hubpos(gfa):
    seglen, steps = {}, None
    for line in open(gfa):
        if line[0] == 'S': _, n, s = line.split('\t', 3)[:3]; seglen[n] = len(s.rstrip('\n'))
        elif line[0] == 'P' and line.split('\t', 2)[1] == ref: steps = line.split('\t')[2].split(',')
    if steps is None: sys.exit(f"no path {ref} in {gfa}")
    pos, off = {}, 0
    for s in steps: pos.setdefault(s[:-1], []).append(off); off += seglen[s[:-1]]
    return {n: p for n, p in pos.items() if len(p) >= mv}
he, hl = hubpos(e), hubpos(l)
ep = sorted(p for v in he.values() for p in v)
near = lambda p: (lambda i: any(0 <= j < len(ep) and abs(ep[j] - p) <= win for j in (i - 1, i)))(bisect.bisect_left(ep, p))
for n, ps in sorted(hl.items(), key=lambda x: -len(x[1])):
    k = sum(map(near, ps))
    print(f"{l}\tnode {n}\t{len(ps)} visits\t{k} within {win} bp of a hub visit of {e} ({len(he)} hubs, {len(ep)} visits)")
log(f"{len(hl)} hubs in {l}, {sum(len(v) for v in hl.values())} visits; {len(he)} hubs in {e}, {len(ep)} visits")
