#!/usr/bin/env python3
"""Hub metric of one GFA: how often the reference path (and every path) steps on the same node.
Usage: hubs.py <gfa> <ref path name> <label>; prints one TSV row (header with --header) to stdout, log to stderr.
Columns: label, nodes, bp, links, paths, ref_steps, ref_nodes_revisited (visited > 1 time), ref_max_visits,
ref_top_node, ref_top_node_len, ref_nodes_ge50 (visited >= 50 times), ref_visits_ge50 (their visits),
ref_nodes_ge50_len1 (of those, 1-bp nodes), median and max over paths of the per-path max visits."""
import sys, time, statistics, collections
H = ("label nodes bp links paths ref_steps ref_nodes_revisited ref_max_visits ref_top_node ref_top_node_len "
     "ref_nodes_ge50 ref_visits_ge50 ref_nodes_ge50_len1 path_max_visits_median path_max_visits_max").split()
if sys.argv[1] == '--header': print('\t'.join(H)); sys.exit()
gfa, ref, label = sys.argv[1:4]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] hubs.py {label}: {m}", file=sys.stderr, flush=True)
log(f"read {gfa}, reference {ref}")
seglen, nl, pmax, refc = {}, 0, [], None
with open(gfa) as f:
    for line in f:
        t = line[0]
        if t == 'S':
            _, n, s = line.split('\t', 3)[:3]; seglen[n] = len(s.rstrip('\n'))
        elif t == 'L': nl += 1
        elif t == 'P':
            _, name, steps = line.split('\t', 3)[:3]
            c = collections.Counter(s[:-1] for s in steps.split(','))
            pmax.append(max(c.values()))
            if name == ref: refc = c
if refc is None: sys.exit(f"hubs.py: no P line named {ref} in {gfa}")
top, mv = refc.most_common(1)[0]
ge50 = [n for n, v in refc.items() if v >= 50]
row = [label, len(seglen), sum(seglen.values()), nl, len(pmax), sum(refc.values()), sum(v > 1 for v in refc.values()), mv, top,
       seglen[top], len(ge50), sum(refc[n] for n in ge50), sum(seglen[n] == 1 for n in ge50), statistics.median(pmax), max(pmax)]
log(' '.join(f"{h}={v}" for h, v in zip(H, row)))
print('\t'.join(map(str, row)))
