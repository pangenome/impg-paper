#!/usr/bin/env python3
"""For every COSIGT region graph (odgi paths -H matrix plus node lengths), the fraction of each path's bp that lies on
nodes shared with at least one other path. A path with fraction 0 is unaligned to the rest of the graph (PGGB built it as
its own nodes), so COSIGT's cosine for it reduces to its own nodes against the sample coverage.
Prints one row per region and path. Usage: cosigt_isolated.py RESULTS_DIR [RESULTS_DIR ...] (COSIGT results/ dirs)"""
import glob, gzip, os, sys

print('region\tpath\tpath_bp\tnodes\tshared_bp_fraction')
seen = set()
for res in sys.argv[1:]:
    for pf in sorted(glob.glob(f'{res}/odgi/paths/*/*/*.tsv.gz')):
        reg = os.path.basename(os.path.dirname(pf))
        if reg in seen:
            continue
        seen.add(reg)
        lf = f'{res}/odgi/view/{os.path.basename(os.path.dirname(os.path.dirname(pf)))}/{reg}/{reg}.node.length.tsv'
        L = dict(l.split() for l in open(lf))
        with gzip.open(pf, 'rt') as f:
            nodes = f.readline().rstrip('\n').split('\t')[1:]
            P = {l.split('\t')[0]: [float(x) for x in l.rstrip('\n').split('\t')[1:]] for l in f}
        ln = [int(L[n]) for n in nodes]
        npaths = [sum(1 for v in P.values() if v[k] > 0) for k in range(len(nodes))]
        for p, v in P.items():
            bp = sum(x * l for x, l in zip(v, ln))
            sh = sum(x * l for x, l, c in zip(v, ln, npaths) if c > 1)
            print(f'{reg}\t{p}\t{int(bp)}\t{sum(1 for x in v if x > 0)}\t{sh / bp:.4f}')
print(f'{len(seen)} region graphs read', file=sys.stderr)
