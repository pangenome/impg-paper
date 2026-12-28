"""Shared code of the two-input rules (graph from FastGA or wfmash alignments, and SYNG index) of impg genotype.
  feat(inp, test, region)   one feature file: names, features that impg keeps, weights ln(H/n), reads of every person
  unify(region)             the common candidates: the sequences of the graph, with the SYNG candidate that overlaps each one most
  Base(regions, tests)      per region the sums of the cosine for every candidate, enough to score all pairs of candidates with matrix products
  run(B, fn, test)          the best pair of every person and region for a score fn(region, test), with the count of haplotypes over QV 33"""
import collections, os, sys, time, numpy as np
from types import SimpleNamespace as NS
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts')
import harness as h
G = h.G; W = f'{G}/ideas/two-inputs'; INP = ('impgd', 'impgw', 'syng'); DEP = {'cmrg-1X': 1, 'cmrg-2X': 2, 'cmrg-5X': 5, 'cmrg-hprc': 30}; TIE = 1e-10
def log(m): print(f"[{time.strftime('%F %T %Z')}] {m}", flush=True)
def feat(inp, t, r):
    z = np.load(f'{G}/feat/{inp}/{t}/{r}.npz'); k = z['kept']; f = NS(names=[str(n) for n in z['names']], samples=[str(s) for s in z['samples']], M=z['M'][:, k].astype(float), X=z['X'][:, k].astype(float), isnode=z['isnode'][k], length=z['length'][k], keys=z['keys'][k])
    n = (f.M > 0).sum(0); f.w = np.log(len(f.names) / np.maximum(n, 1)); f.w[n == 0] = 0; f.n = n
    if inp == 'syng': f.anchors = z['anchors']
    else: f.order = z['graph_order']
    return f
def overlap(names, q):   # for every name of q the row in names that overlaps it most, with the bases
    by = collections.defaultdict(list)
    for i, n in enumerate(names): c, a, b = h.split(n); by[c].append((a, b, i))
    o = []
    for n in q: c, a, b = h.split(n); z = max(((min(b, y) - max(a, x), i) for x, y, i in by.get(c, ())), default=(0, -1)); o.append(z if z[0] > 0 else (0, -1))
    return o
def unify(graph, syng):   # row of SYNG for every candidate of the graph, -1 = none
    return np.array([i for _, i in overlap(syng, graph)])
def tie_rank(names, order):   # impg: tied pairs go by NAME1$NAME2, the two names in the order of the graph
    iu = np.triu_indices(len(names)); k = ['$'.join(names[q] for q in sorted((a, b), key=lambda q: order[q])) for a, b in zip(*iu)]
    o = np.empty(len(k), int); o[sorted(range(len(k)), key=k.__getitem__)] = np.arange(len(k)); return o
def high(m, names, truth):   # haplotypes over QV 33 of every pair of candidates (harness.Mat.pair)
    ix = [m.ix(n) for n in names]; a, b = (m.t[x] for x in truth); q = m.q[ix][:, [a, b]].astype(float); i, j = np.triu_indices(len(names)); one = q[i, 0] + q[j, 1] >= q[i, 1] + q[j, 0]
    return np.where(one, (q[i, 0] > 33) * 1 + (q[j, 1] > 33), (q[i, 1] > 33) * 1 + (q[j, 0] > 33)).astype(np.uint8), np.where(one, q[i, 0] + q[j, 1], q[i, 1] + q[j, 0])
