#!/usr/bin/env python3
"""Per region, what node-count bags cannot see, from the copy/order diagnostics lines of the prototype (85-cnvar.sh, variant 0 logs).
The line does not depend on the sample (candidates and mask come from the panel or graph only), so we take it from every sample and
stop if two samples disagree. Usage: 86-cnvar-diag.py OUT.tsv LABEL=GLOB ...   (GLOB of genotype cos / genotype-infer logs)
Columns: path, region, candidates, nodes, nodes on every candidate, of them with different copy numbers, candidate pairs, pairs with
equal node-count bags, of them equal walks (same order, up to reversal), different walks, of them with different edge sets."""
import glob, re, sys, time
DREG = re.compile(r'\] (\S+): copy/order diagnostics: (\d+) candidates, (\d+) nodes, (\d+) on every candidate, (\d+) of them with different copy numbers; (\d+) candidate pairs, (\d+) with equal node-count bags: (\d+) equal walks, (\d+) different walks, (\d+) of them with different edges')
def log(m): print(f"[{time.strftime('%FT%T%z')}] 86-cnvar-diag: {m}", file=sys.stderr, flush=True)
out, specs = sys.argv[1], sys.argv[2:]
rows = {}
for spec in specs:
    label, pat = spec.split('=', 1); files = sorted(glob.glob(pat)); n = 0
    if not files: sys.exit(f'{label}: no file matches {pat}')
    for f in files:
        # graph logs: one region per file, named by its directory (the region label in the line is all-graph-paths)
        reg_of_file = f.split('/')[-2]
        for m in map(DREG.search, open(f)):
            if not m: continue
            reg = m.group(1) if label.startswith('syng') else reg_of_file
            v = tuple(int(x) for x in m.groups()[1:]); n += 1
            if (label, reg) in rows and rows[label, reg] != v: sys.exit(f'{label} {reg}: {f} gives {v}, an earlier log {rows[label, reg]}')
            rows[label, reg] = v
    log(f'{label}: {len(files)} logs, {n} diagnostics lines, {sum(k[0] == label for k in rows)} regions')
with open(out, 'w') as o:
    o.write('path\tregion\tcandidates\tnodes\tnodes_on_all\tnodes_on_all_diff_copies\tcandidate_pairs\tpairs_equal_bags\tpairs_equal_walks\tpairs_diff_walks\tpairs_diff_edges\n')
    for (label, reg), v in sorted(rows.items()): o.write('\t'.join([label, reg] + list(map(str, v))) + '\n')
for label in sorted({k[0] for k in rows}):
    v = [x for k, x in rows.items() if k[0] == label]
    log(f'{label}: {len(v)} regions; regions with nodes on every candidate at different copy numbers {sum(x[3] > 0 for x in v)} ({sum(x[3] for x in v)} nodes); '
        f'equal-bag pairs {sum(x[5] for x in v)} of {sum(x[4] for x in v)}: equal walks {sum(x[6] for x in v)}, different walks {sum(x[7] for x in v)}, '
        f'different edges {sum(x[8] for x in v)} (in {sum(x[8] > 0 for x in v)} regions)')
