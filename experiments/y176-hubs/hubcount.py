#!/usr/bin/env python3
"""Hub count of one GFA. A hub is a 1-bp node that the reference path visits at least T times.
Usage: hubcount.py <gfa> <ref path> <label>   (--header for the header); one TSV row to stdout, log to stderr.
Columns: label, nodes, node bp, links, paths, ref steps, ref max visits, its node length, then for T = 10 and 50:
1-bp hubs, their ref visits, all nodes (any length) with >= T ref visits; median and max over paths of the per-path max visits."""
import sys, time, statistics, collections
H = ("label nodes bp links paths ref_steps ref_max_visits ref_top_len hubs1bp_ge10 hub_visits_ge10 nodes_ge10 "
     "hubs1bp_ge50 hub_visits_ge50 nodes_ge50 path_max_median path_max_max").split()
if sys.argv[1] == '--header': print('\t'.join(H)); sys.exit()
gfa, ref, label = sys.argv[1:4]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] hubcount.py {label}: {m}", file=sys.stderr, flush=True)
log(f"read {gfa}, reference {ref}")
seglen, nl, pmax, refc = {}, 0, [], None
with open(gfa) as f:
    for line in f:
        if line[0] == 'S':
            _, n, s = line.split('\t', 3)[:3]; seglen[n] = len(s.rstrip('\n'))
        elif line[0] == 'L': nl += 1
        elif line[0] == 'P':
            _, name, steps = line.split('\t', 3)[:3]
            c = collections.Counter(s[:-1] for s in steps.split(','))
            pmax.append(max(c.values()))
            if name == ref: refc = c
if refc is None: sys.exit(f"hubcount.py: no P line named {ref} in {gfa}")
top, mv = refc.most_common(1)[0]
row = [label, len(seglen), sum(seglen.values()), nl, len(pmax), sum(refc.values()), mv, seglen[top]]
for t in (10, 50):
    hubs = [n for n, v in refc.items() if v >= t and seglen[n] == 1]
    row += [len(hubs), sum(refc[n] for n in hubs), sum(v >= t for v in refc.values())]
row += [statistics.median(pmax), max(pmax)]
log(' '.join(f"{h}={v}" for h, v in zip(H, row)))
print('\t'.join(map(str, row)))
