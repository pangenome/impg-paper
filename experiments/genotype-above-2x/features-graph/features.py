#!/usr/bin/env python3
"""Files of the graph features (feat/README.md): joins the counts of gaf2feat for all people of a test and compares each node pack with the stored one.
  features.py list INPUT PANEL PART PARTS [REGION...]   "TEST REGION PERSON" lines, longest regions first
  features.py mask INPUT PANEL PROCESSES             compares the features of every graph with the mask files
  features.py join INPUT PANEL TEST REGION WORK      WORK/PERSON.feat.tsv and .reads.gz to feat/INPUT/TEST/REGION.npz, feat/reads/graph[-wfmash]/TEST/REGION.tsv.gz and graph-run/stats/INPUT/TEST/REGION.tsv"""
import collections, gzip, os, pickle, re, shutil, sys, numpy as np
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness
from concurrent.futures import ProcessPoolExecutor
G = harness.G; M = '/moosefs/guarracino/impg-paper'; N = f'{M}/genotype-human-new'; X = f'{M}/genotype-human-cross'
TESTS = {'cmrg-hprc': ('cmrg-hprc', 'cmrg-5X', 'cmrg-2X', 'cmrg-1X'), 'cmrg-hgsvc': ('cmrg-hgsvc', 'cmrg-new'), 'sv-hprc': ('sv-hprc', 'sv-new'), 'sv-hgsvc': ('sv-hgsvc',)}
GRAPH = {'cmrg-hprc': f'{N}/cmrg-hprc/graphs', 'cmrg-hgsvc': f'{N}/cmrg-new/graphs', 'sv-hprc': f'{N}/sv-new/graphs', 'sv-hgsvc': f'{M}/genotype-human-sv/graphs'}
STORED = {'cmrg-hprc': (f'{M}/genotype-human-full38/tux09', f'{M}/genotype-human-full38/tux08'), 'cmrg-hgsvc': (f'{X}/cmrg-hgsvc/out/tux09', f'{X}/cmrg-hgsvc/out/tux08'),
          'sv-hprc': (f'{X}/sv-hprc/out/tux07',) * 2, 'sv-hgsvc': (f'{M}/genotype-human-sv/out/tux09', f'{M}/genotype-human-sv/out/tux08')}   # runs of FastGA and wfmash
def stored_dir(a, t): return (STORED[t][a == 'impgw'] if t in STORED else f'{N}/{t}/out/all') + f'/run/{a}'
def people(t): return sorted({s for s, _ in harness.truth(t)})
def size(r): c, a, b = r.split('_'); return int(b) - int(a)
def graph(f):   # node lengths, paths as signed node ids
    ln, P = {}, {}
    for l in open(f):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': ln[int(c[1])] = len(c[2])
        elif c[0] == 'P': P[c[1]] = [int(x[:-1]) * (1 if x[-1] == '+' else -1) for x in c[2].split(',')]
        elif c[0] == 'W': sys.exit(f'{f}: W line')
    return ln, P
def edge(a, b): return min((a, b), (-b, -a))                              # edge_key of impg
def name(e): return ''.join(('<' if x < 0 else '>') + str(abs(x)) for x in (-e[1], -e[0]))   # feature_name of impg
def matrix(ln, P):   # features in the order of impg: nodes by id, then edges by key, counts of every candidate
    names = sorted(P); nodes = sorted(ln); C = [collections.Counter(map(abs, P[n])) for n in names]; E = [collections.Counter(edge(a, b) for a, b in zip(P[n], P[n][1:])) for n in names]
    edges = sorted(set().union(*E)); ix = {k: i for i, k in enumerate(nodes)} | {k: len(nodes) + i for i, k in enumerate(edges)}; m = np.zeros((len(names), len(ix)), 'u2')
    for i, c in enumerate(zip(C, E)):
        for d in c:
            for k, v in d.items(): m[i, ix[k]] = v
    return names, nodes, edges, ix, m
def pack(f): return {int(c[0]): (int(c[1]), float(c[2])) for c in (l.split('\t') for l in gzip.open(f, 'rt') if l[0] != '#')}
def features(a, p, r):   # graph and matrix of a region, stops when they are not those of the mask file
    ln, P = graph(f'{GRAPH[p]}/{a}/{r}/g.gfa'); names, nodes, edges, ix, m = matrix(ln, P); V, keep, _ = pickle.load(open(f'{G}/in/mask/{p}.{a}/{r}.pkl', 'rb'))
    kn = {int(k) for k in keep if isinstance(k, str)}; kept = np.array([n in kn for n in nodes] + [abs(x) in kn and abs(y) in kn for x, y in edges])
    vn = np.array([[V[n].get(str(k), 0) for k in nodes] for n in names]); assert set(V) == set(names) and (vn == m[:, :len(nodes)]).all() and kept.sum() == len(keep), f'{a} {p} {r}: the mask file has other features'
    return ln, P, names, nodes, edges, ix, m, kn, kept
def look(q): f = features(*q); return len(f[2]), len(f[3]), len(f[4]), int(f[8].sum()), int(f[6].max())
def join(a, p, t, r, w):
    ln, P, names, nodes, edges, ix, m, kn, kept = features(a, p, r)
    S = people(t); x = np.zeros((len(S), len(ix))); st = open(f'{w}/stats.tsv', 'w'); D = stored_dir(a, t) + '/' + r
    print('test', 'region', 'person', 'gaf_records', 'gaf_records_stored', 'edges_of_reads', 'edges_of_reads_stored', 'nodes', 'nodes_stored', 'node_records_equal', 'weighted_bp_equal_to_the_bit', 'weighted_bp_largest_difference', 'masked_nodes', 'masked_nodes_stored', 'features_used', 'features_used_stored', 'sam_records', 'read_lines', sep='\t', file=st)
    for i, s in enumerate(S):
        q, info = {}, {}
        for l in open(f'{w}/{s}.feat.tsv'):
            c = l.rstrip('\n').split('\t')
            if c[0] == 'N': q[int(c[1])] = int(c[2]), float(c[3]); x[i, ix[int(c[1])]] = float(c[3]) / ln[int(c[1])]
            elif c[0] == 'E':
                k = edge(*(int(z[1:]) * (1 if z[0] == '>' else -1) for z in re.findall('[<>][0-9]+', c[1])))
                if k in ix: x[i, ix[k]] = float(c[3])
            else: info[c[1]] = int(c[2])
        o = pack(f'{D}/{s}.pack.tsv.gz'); h = dict(l[1:].rstrip('\n').split('\t')[:2] for l in open(f'{D}/{s}.cos.tsv') if l[0] == '#' and '\t' in l)
        g = re.search(r'gaf: (\d+) GAF records, (\d+) distinct edges', open(f'{D}/{s}.cos.log').read()); u = set(q) | set(o); z = (0, 0.)
        print(t, r, s, info['gaf_records'], g[1], info['edges'], g[2], len(q), len(o), int(all(q.get(k, z)[0] == o.get(k, z)[0] for k in u)), int(q == o), max((abs(q.get(k, z)[1] - o.get(k, z)[1]) for k in u), default=0),
              len(nodes) - len(kn), h['masked_nodes'], int(kept.sum()), h['locus_features'], info['sam_records'], info['read_lines'], sep='\t', file=st)
    st.close(); O = f'{G}/feat/{a}/{t}'; R = f"{G}/feat/reads/graph{'-wfmash' if a == 'impgw' else ''}/{t}"; Q = f'{G}/feat/graph-run/stats/{a}/{t}'; [os.makedirs(d, exist_ok=True) for d in (O, R, Q)]
    with open(f'{R}/{r}.tmp', 'wb') as f:   # one gzip member per person
        f.write(gzip.compress(b'sample\tread\tmate\tread_length\tread_start\tread_end\tpath\tpath_start\tpath_end\tmapq\tedits\trecords\n'))
        for s in S: shutil.copyfileobj(open(f'{w}/{s}.reads.gz', 'rb'), f)
    os.rename(f'{R}/{r}.tmp', f'{R}/{r}.tsv.gz'); shutil.copy(f'{w}/stats.tsv', f'{Q}/{r}.tsv'); at = {n: i for i, n in enumerate(P)}
    np.savez_compressed(f'{O}/{r}.tmp.npz', names=np.array(names), keys=np.array([str(n) for n in nodes] + [name(e) for e in edges]), isnode=np.arange(len(ix)) < len(nodes), kept=kept,
                        length=np.array([ln[n] for n in nodes] + [0] * len(edges), 'i4'), M=m, samples=np.array(S), X=x.astype('f4'), graph_order=np.array([at[n] for n in names], 'i4'))
    os.rename(f'{O}/{r}.tmp.npz', f'{O}/{r}.npz'); print(f'join {a} {t} {r}: {len(names)} candidates, {len(nodes)} nodes, {len(edges)} edges, {int(kept.sum())} features used, {len(S)} people', flush=True)
if __name__ == '__main__':
    if sys.argv[1] == 'list':   # person after person at 30X, so that the people of the region with the most memory do not run together
        p, i, n, only = sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6:]; R = sorted(harness.regions(TESTS[p][0]), key=size)[::-1][i - 1::n]; d = lambda t: int(t[5]) if t.endswith('X') else 30
        J = [(k if p != 'cmrg-hprc' else 0, -size(r) * d(t), t, r, s) for t in TESTS[p] for k, s in enumerate(people(t)) for r in R if not only or r in only]; print(*(' '.join(j[2:]) for j in sorted(J)), sep='\n')
    elif sys.argv[1] == 'mask':
        a, p, n = sys.argv[2], sys.argv[3], int(sys.argv[4]); R = sorted(harness.regions(TESTS[p][0]), key=size)[::-1]
        with ProcessPoolExecutor(n) as ex: v = list(ex.map(look, [(a, p, r) for r in R]))
        print(f'{a} {p}: {len(v)} regions as in the mask files, largest: {max(x[0] for x in v)} candidates, {max(x[1] for x in v)} nodes, {max(x[2] for x in v)} edges, {max(x[3] for x in v)} features used, a candidate visits a feature up to {max(x[4] for x in v)} times', flush=True)
    else: join(*sys.argv[2:])
