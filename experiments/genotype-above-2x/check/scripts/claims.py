"""Every number of the table of RESULT against the recount. Usage: claims.py claims.txt PREFIX.nine.tsv OUT.tsv"""
import collections, csv, sys
C = {(x['test'], x['scope'], x['class'], x['program']): int(x['haplotypes']) for x in csv.DictReader(open(sys.argv[2]), delimiter='\t')}; P = ('cosigt', 'locityper', 'fastga_now', 'wfmash_now', 'syng_now', 'impgd_new', 'impgw_new', 'syng_new', 'impgd+syng_new'); n = bad = 0; o = open(sys.argv[3], 'w'); print('test', 'scope', 'class', 'program', 'claimed', 'recount', 'same', sep='\t', file=o)
for l in open(sys.argv[1]):
    t, s, c, N, *v = l.split()
    for p, a in [('n', N)] + list(zip(P, v)):
        b = C.get((t, s, 'n', 'cosigt'), 0) if p == 'n' else C.get((t, s, c, p), 0); n += 1; bad += int(a) != b; print(t, s, c, p, a, b, int(a) == b, sep='\t', file=o)
        if int(a) != b: print('DIFFERENT', t, s, c, p, a, b)
print(f'{n} numbers, {bad} different')
