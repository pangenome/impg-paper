#!/usr/bin/env python3
"""Sum of the tables of human-count.py: haplotypes with a QV above 33 per test and program, and every person and region where base and half call other haplotypes.
A no call counts as wrong. Usage: human-table.py COUNT_DIR; writes the sums to COUNT_DIR/summary.tsv and the changed calls to COUNT_DIR/changed.tsv"""
import csv, glob, sys
D = sys.argv[1]; P = ('base', 'half', 'cosigt', 'locityper'); T = {}
for f in sorted(glob.glob(f'{D}/*-*.tsv')):
    for r in csv.DictReader(open(f), delimiter='\t'): T.setdefault(r['test'], {})[r['program'], r['sample'], r['region']] = r
q = lambda r: [-1 if r[c] == 'NA' else float(r[c]) for c in ('QV_1', 'QV_2')]; high = lambda r: sum(x > 33 for x in q(r))
with open(f'{D}/summary.tsv', 'w') as s, open(f'{D}/changed.tsv', 'w') as c:
    print('test', 'regions', 'calls', 'haplotypes', *(f'{p}_above_33' for p in P), 'half_divided_calls', 'high_in_divided_calls_base', 'high_in_divided_calls_half', 'changed_calls', sep='\t', file=s)
    print('test', 'sample', 'region', 'base_QV_1', 'base_QV_2', 'half_QV_1', 'half_QV_2', 'cosigt_QV_1', 'cosigt_QV_2', 'locityper_QV_1', 'locityper_QV_2', 'base_call', 'half_call', sep='\t', file=c)
    for t, R in T.items():
        K = sorted({k[1:] for k in R}); div = [k for k in K if ';' in R['half', *k]['call']]; ch = [k for k in K if sorted(R['base', *k]['call'].split(',')) != sorted(R['half', *k]['call'].split(','))]
        print(t, len({k[1] for k in K}), len(K), 2 * len(K), *(sum(high(R[p, *k]) for k in K) for p in P), len(div), *(sum(high(R[p, *k]) for k in div) for p in ('base', 'half')), len(ch), sep='\t', file=s)
        for k in ch: print(t, *k, *(R[p, *k][c_] for p in P for c_ in ('QV_1', 'QV_2')), R['base', *k]['call'], R['half', *k]['call'], sep='\t', file=c)
