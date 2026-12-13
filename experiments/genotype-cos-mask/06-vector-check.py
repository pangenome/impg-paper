#!/usr/bin/env python3
"""Check that impg's sample vector equals COSIGT's on the same graph and GAF: impg project --weight-queries
length-normalized weight (pack weighted_bp / segment length) against gafpack --len-scale --weight-queries, per node.
Usage: 06-vector-check.py GG_GRAPH_DIR COSIGT_DIR SAMPLES REGION...; prints per region and sample: nodes, nodes differing
by more than 1e-6 relative, max relative difference."""
import gzip, sys
gg, cd, samples = sys.argv[1:4]
print('region\tsample\tnodes\tnodes_differ\tmax_rel_diff')
for r in sys.argv[4:]:
    seglen = {l.split('\t')[1]: len(l.split('\t')[2].rstrip('\n')) for l in open(f'{gg}/{r}/g.gfa') if l.startswith('S\t')}
    for s in samples.split(','):
        imp = {}
        for l in open(f'{gg}/{r}/{s}.proj_wq/sample.pack.tsv'):
            if l.startswith('#'): continue
            n, c, wbp = l.rstrip('\n').split('\t'); imp[n] = float(wbp) / seglen[n]
        h, v = [x.rstrip('\n').split('\t') for x in gzip.open(f'{cd}/{r}/{s}.gafpack.gz', 'rt')][:2]
        gp = {k.removeprefix('node.'): float(x) for k, x in zip(h[1:], v[1:])}
        assert set(imp) <= set(gp), f'{r} {s}: impg nodes outside gafpack'
        d = [abs(imp.get(n, 0.0) - x) / max(abs(x), 1e-12) for n, x in gp.items() if not (x == 0 and imp.get(n, 0.0) == 0)]
        print(f'{r}\t{s}\t{len(gp)}\t{sum(x > 1e-6 for x in d)}\t{max(d) if d else 0:.3g}')
