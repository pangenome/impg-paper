#!/usr/bin/env python3
"""Proof of the graph features: the score of impg genotype rebuilt from feat/INPUT/TEST/REGION.npz for every person and region, against the calls of the stored runs (REGION/PERSON.cos.tsv) and the counts of harness.py.
Usage: proof.py INPUT PROCESSES TEST...   Out: graph-run/proof/INPUT.TEST.calls.tsv (one row per person and region), one summary row per test and part on stdout"""
import collections, os, re, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from features import G, harness, stored_dir
TIE = 1e-10
def rebuild(z, x, kept):   # all pairs of candidates for one person: cosine, norm of the pair, norm of the person, and the cosine of every candidate alone
    M = z['M'][:, kept].astype(float); x = x[kept].astype(float); n = (M > 0).sum(0); w = np.log(len(M) / n)
    if not (w * x).any(): w = np.ones(len(n))      # impg ranks with weight 1 when no weighted feature has reads
    assert x.any(), 'a person without coverage, the stored runs have a call for everybody'
    d = M @ (w * x); g = (M * w) @ M.T; q = np.diag(g); norm = np.sqrt(np.maximum(q[:, None] + q + 2 * g, 0)); s = np.sqrt((w * x * x).sum()); n1 = np.sqrt(q)
    return np.divide(d[:, None] + d, norm * s, out=np.zeros_like(g), where=norm > 0), norm, s, np.divide(d, n1 * s, out=np.zeros_like(d), where=n1 > 0)
def region(a):   # every person of one region: the stored call beside the rebuilt one
    inp, t, r = a; z = dict(np.load(f'{G}/feat/{inp}/{t}/{r}.npz')); names = [str(n) for n in z['names']]; at = {n: i for i, n in enumerate(names)}; o = z['graph_order']; out = []; iu = np.triu_indices(len(names))
    for s, x in zip(map(str, z['samples']), z['X']):
        c = [l.rstrip('\n').split('\t') for l in open(f'{stored_dir(inp, t)}/{r}/{s}.cos.tsv') if l[0] != '#'][0]; pair = [at[n] for n in c[8].split(',')]
        e = re.search(r'edge features: (\d+) candidate edges, (\d+) crossed', open(f'{stored_dir(inp, t)}/{r}/{s}.cos.log').read()); ke = z['kept'] & ~z['isnode']; same = int((ke.sum(), (x[ke] > 0).sum()) == (int(e[1]), int(e[2])))
        cos, norm, xn, own = rebuild(z, x, z['kept']); v = cos[iu]; top = v.max(); T = np.flatnonzero(top - v < TIE)
        f = min(([names[q] for q in sorted((iu[0][k], iu[1][k]), key=lambda q: o[q])] for k in T), key='$'.join)   # first of the tied pairs, by the names in the order of the graph
        f = sorted(f, key=lambda n: (-round(own[at[n]], 12), n))   # impg writes the candidate with the higher own cosine first
        i, j = pair; out.append((r, s, names[i], names[j], *f, int(sorted(f) == sorted((names[i], names[j]))), int(top - cos[i, j] < TIE), len(T), float(c[3]), cos[i, j], top, float(c[6]) - xn, float(c[7]) - norm[i, j], same))
    return out
if __name__ == '__main__':
    inp, n, tests = sys.argv[1], int(sys.argv[2]), sys.argv[3:]; prog = {'impgd': 'fastga', 'impgw': 'wfmash'}[inp]; os.makedirs(f'{G}/feat/graph-run/proof', exist_ok=True)
    print('input', 'test', 'regions', 'part', 'sample_regions', 'same_pair', 'names_in_the_same_order', 'stored_pair_first_or_tied', 'high_stored', 'high_rebuilt', 'haplotypes', 'largest_difference_of_the_cosine', 'of_the_sample_norm', 'of_the_pair_norm', 'nodes_equal_to_the_bit', 'gaf_records_equal', 'read_edges_equal', 'used_edges_equal', 'mask_equal', sep='\t', flush=True)
    for t in tests:
        R = [r for r in harness.regions(t) if os.path.exists(f'{G}/feat/{inp}/{t}/{r}.npz')]
        with ProcessPoolExecutor(n) as ex: rows = [x for v in ex.map(region, [(inp, t, r) for r in sorted(R, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))]) for x in v]
        with open(f'{G}/feat/graph-run/proof/{inp}.{t}.calls.tsv', 'w') as f:
            print('region', 'person', 'stored_1', 'stored_2', 'rebuilt_1', 'rebuilt_2', 'same_pair', 'stored_tied_with_first', 'tied_pairs', 'cosine_in_the_stored_table', 'cosine_rebuilt', 'highest_cosine', 'sample_norm_difference', 'pair_norm_difference', 'used_edges_equal', sep='\t', file=f); [print(*x, sep='\t', file=f) for x in rows]
        st = collections.defaultdict(dict)
        for r in R:
            for l in list(open(f'{G}/feat/graph-run/stats/{inp}/{t}/{r}.tsv'))[1:]: c = l.rstrip('\n').split('\t'); st[r][c[2]] = c
        old = harness.stored(t)[prog]; new = harness.score(t, {(x[1], x[0]): (x[4], x[5]) for x in rows}); P = harness.part(t); same = {(x[1], x[0]): x[6] for x in rows}; new = {k: old[k][2:] if v == 'own' and same[k] else v for k, v in new.items()}   # own: a call without a sequence of the QV matrix
        lost = sum(v == 'own' for v in new.values()); print(f'{inp} {t}: {lost} calls without a QV', file=sys.stderr, flush=True)
        for part in ('all', 'tune', 'hold'):
            rs = {r for r in R if part in ('all', P[r])}; Q = [x for x in rows if x[0] in rs]; a = harness.count({k: v and v[2:] for k, v in old.items() if k[1] in rs}); b = harness.count(new, rs); c = [st[x[0]][x[1]] for x in Q]
            print(inp, t, len(rs), part, len(Q), sum(x[6] for x in Q), sum(x[2:4] == x[4:6] for x in Q), sum(x[7] for x in Q), a['high'], b['high'], f"{a['n']}/{b['n']}", *(f'{max((abs(d(x)) for x in Q), default=0):.2e}' for d in (lambda x: x[9] - x[10], lambda x: x[12], lambda x: x[13])),
                  sum(x[10] == '1' for x in c), sum(x[3] == x[4] for x in c), sum(x[5] == x[6] for x in c), sum(x[14] for x in Q), sum(x[12] == x[13] and x[14] == x[15] for x in c), sep='\t', flush=True)
