#!/usr/bin/env python3
"""Score A of impg and COSIGT on the windows both scored (bp fraction both_correct), per sample, from agreement.py summaries.
Usage: 07-cosigt-table.py COSIGT_DIR NAME...   (reads COSIGT_DIR/agreement.NAME.summary.tsv)"""
import collections, sys
d, names = sys.argv[1], sys.argv[2:]
S = ['pos.S288C.10', 'pos.S288C.30', 'pos.AIS.10', 'pos.AIS.30', 'sim.2', 'sim.5', 'sim.10', 'sim.30', 'sra.AIS']
cos = {}
print('| run | ' + ' | '.join(f'{s} impg/COSIGT' for s in S) + ' |'); print('|' + '---|' * (len(S) + 1))
for n in names:
    bp = collections.defaultdict(dict)
    for l in list(open(f'{d}/agreement.{n}.summary.tsv'))[1:]:
        s, c, _, b = l.split('\t')[:4]; bp[s][c] = int(b)
    cells = []
    for s in S:
        t = sum(bp[s].values()); i = (bp[s]['both'] + bp[s]['only_impg']) / t; c = (bp[s]['both'] + bp[s]['only_cosigt']) / t
        cells.append(f'{i:.4f}/{c:.4f}')
    print(f'| {n} | ' + ' | '.join(cells) + ' |')
