# estimated.identity of the fixed impg against the count with every gap once (pairs.npy of experiments/similarity-check), every pair of sequences of the 5 gene regions and 1,225 windows
import csv, sys, collections, numpy as np
O, P, B = sys.argv[1:4]; X = np.load(f'{P}/pairs.npy', mmap_mode='r'); C = {c: i for i, c in enumerate(open(f'{P}/pairs.cols').read().split())}
reg = [l.split()[3] for s in ('genes', 'windows') for l in open(f'{B}/{s}.bed')]; N = {}
for l in open(f'{P}/names.tsv'): r, i, n = l.rstrip('\n').split('\t'); N[r, int(i)] = n
R = np.asarray(X[:, 0]).astype(int); order = np.argsort(R, kind='stable'); cut = np.searchsorted(R[order], np.arange(len(reg) + 1)); t = collections.Counter(); ex = []
for g, name in enumerate(reg):
    new = {(r['group.a'], r['group.b']): float(r['estimated.identity']) for r in csv.DictReader(open(f'{O}/{name}.ind.tsv'), delimiter='\t')}; k = 'genes' if g < 5 else 'windows'
    x = np.asarray(X[order[cut[g]:cut[g + 1]]]); m = x[:, C['msa_eq']]; e = m / np.maximum(m + x[:, C['msa_x']] + x[:, C['msa_gaps']], 1); a = x[:, C['af_eq']] / np.maximum(x[:, C['af_eq']] + x[:, C['af_x']] + x[:, C['af_gaps']], 1)
    for j in range(len(x)):
        p = N[name, int(x[j, 1])], N[name, int(x[j, 2])]; v = new.get(p, new.get(p[::-1])); t[k, 'pairs'] += 1; t[k, 'no row, counted as 0'] += v is None; v = v or 0.0; d = abs(v - e[j]); t[k, 'equal to the count'] += d <= 2e-6
        if d > 2e-6 and len(ex) < 10: ex.append((name, *p, v, e[j]))
        t[k, 'lower than before'] += v < x[j, C['identity']] - 1e-6; t[k, 'above 0.01 from ksw2 before'] += abs(x[j, C['identity']] - a[j]) > .01; t[k, 'above 0.01 from ksw2 now'] += abs(v - a[j]) > .01
for k, v in sorted(t.items()): print(*k, v, sep='\t')
print('examples that differ', ex)
