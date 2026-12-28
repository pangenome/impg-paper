#!/usr/bin/env python3
"""Compact read tables of a region: which panel sequences fit every read, from the read files of the first phase.
Graph (impgd, impgw): a line is one place of a read on the graph, score = aligned bases - 5 x edits (bwa-mem2: match 1, mismatch -4). A sequence fits when it holds the path of a place with the best score of the read (up to 4 points less), near = 5 to 9 points less.
SYNG: a sequence fits when it holds as many syncmers of the read as the best sequence, near = one syncmer less.
Graph: a read whose mate is not among the reads of the region is left out when the others have mates (single.py: it lies off the true pair 22 times more often), INPUT.all keeps it. SYNG keeps these reads, INPUT.pairs leaves them out (more errors, table syngpairs.tsv).
Out: cache/reads/INPUT/TEST/REGION.npz
  U        distinct vectors of copies (how many times each candidate holds the read), uint8, row 0 = zeros
  s, frag, mate, a, b, e, al, node, off   one entry per read: person, fragment, mate, row of U that fits, row of U that is near, edits of the best place, aligned bases, node and base under the middle of the read (graph, first best place)
  records_differ   distinct paths where the number of records is not the number of copies on all candidates
Usage: reads.py INPUT PROCESSES TEST..."""
import gzip, os, subprocess, sys, time, numpy as np, numba as nb, pandas as pd
from concurrent.futures import ProcessPoolExecutor
import ev
G, D = ev.G, ev.D; M = '/moosefs/guarracino/impg-paper'; OLD = f'{M}/genotype-human-new/cmrg-hprc/graphs'
PANEL = {t: 'cmrg-hprc' for t in ev.CMRG} | {'cmrg-hgsvc': 'cmrg-new', 'cmrg-new': 'cmrg-new', 'sv-hprc': 'sv-new', 'sv-new': 'sv-new', 'sv-hgsvc': 'sv-hgsvc'}   # graphs of each test (feat/README.md)
def gfa(inp, t, r): return f'{M}/genotype-human-sv/graphs/{inp}/{r}/g.gfa' if PANEL[t] == 'sv-hgsvc' else f'{M}/genotype-human-new/{PANEL[t]}/graphs/{inp}/{r}/g.gfa'
def graph(f):   # node lengths and walks as signed node ids
    ln, P = {}, {}
    for l in open(f):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': ln[int(c[1])] = len(c[2])
        elif c[0] == 'P': P[c[1]] = np.array([int(x[:-1]) * (1 if x[-1] == '+' else -1) for x in c[2].split(',')], 'i8')
    return ln, P
@nb.njit(cache=True)
def occ(ptr, val, W, own, start, pos, K):   # copies of every path on every candidate, both strands
    n = len(ptr) - 1; o = np.zeros((n, K), np.uint16)
    for p in range(n):
        a, b = ptr[p], ptr[p + 1]; v = abs(val[a])
        for q in range(start[v], start[v + 1]):
            i = pos[q]; ok = True
            if W[i] == val[a]:
                for t in range(1, b - a):
                    if i + t >= len(W) or W[i + t] != val[a + t]: ok = False; break
                if ok: o[p, own[i]] += 1
            else:
                for t in range(1, b - a):
                    if i - t < 0 or W[i - t] != -val[a + t]: ok = False; break
                if ok: o[p, own[i]] += 1
    return o
def index(walks, nmax):
    W = np.concatenate([np.concatenate([w, [0]]) for w in walks]); own = np.concatenate([np.full(len(w) + 1, i) for i, w in enumerate(walks)]); a = np.abs(W); pos = np.argsort(a, kind='stable'); start = np.searchsorted(a[pos], np.arange(nmax + 2)); return W, own, start, pos
def rows(f, cols, dt):
    p = subprocess.Popen(['zcat', f], stdout=subprocess.PIPE); h = p.stdout.readline().decode().lstrip('#').rstrip('\n').split('\t'); d = pd.read_csv(p.stdout, sep='\t', names=h, usecols=cols, dtype=dt, engine='c', quoting=3); assert p.wait() == 0; return d
class Vec:   # distinct vectors
    def __init__(s, K): s.d = {bytes(np.zeros(K, 'u1')): 0}
    def ids(s, V): V = np.minimum(V, 255).astype('u1'); return np.array([s.d.setdefault(bytes(v), len(s.d)) for v in V], 'i4')
    def table(s, K): return np.frombuffer(b''.join(s.d), 'u1').reshape(-1, K)
def combine(rd, pid, sel, n, V, O):   # sum of the vectors of the selected lines of every read
    out = np.zeros(n, 'i4'); r = rd[sel]; p = pid[sel]; c = np.bincount(r, minlength=n); vi = V.ids(O); one = c[r] == 1; out[r[one]] = vi[p[one]]; r, p = r[~one], p[~one]
    if len(r):
        q = np.lexsort((p, r)); r, p = r[q], p[q]; cut = np.flatnonzero(np.diff(r)) + 1; memo = {}
        for i, g in zip(r[np.concatenate([[0], cut])], np.split(p, cut)):
            k = tuple(g)
            if k not in memo: memo[k] = V.ids(O[list(k)].sum(0, dtype='i8')[None])[0]
            out[i] = memo[k]
    return out
def one_graph(a):
    inp, t, r = a; alls = '.all' * inp.endswith('.all'); inp = inp.removesuffix('.all'); t0 = time.time(); z = np.load(f'{G}/feat/{inp}/{t}/{r}.npz'); names = [str(n) for n in z['names']]; S = {str(s): i for i, s in enumerate(z['samples'])}; ln, P = graph(gfa(inp, t, r)); K = len(names)
    d = rows(f"{G}/feat/reads/{'graph' if inp == 'impgd' else 'graph-wfmash'}/{t}/{r}.tsv.gz", ['sample', 'read', 'mate', 'read_length', 'read_start', 'read_end', 'path', 'path_start', 'path_end', 'edits', 'records'], {'sample': 'category', 'read': str, 'path': str, 'mate': 'u1'})
    if not alls and (d['mate'] > 0).any(): d = d[d['mate'] > 0].reset_index(drop=True)
    s = d['sample'].cat.categories.map(S).to_numpy()[d['sample'].cat.codes.to_numpy()]; frag = pd.factorize(pd.Series(s).astype(str) + ' ' + d['read'])[0]; rd = pd.factorize(frag.astype('i8') * 3 + d['mate'].to_numpy())[0]; n = rd.max() + 1
    pid, paths = pd.factorize(d['path']); nm = max(ln); lp = [np.array(p.replace('>', ' ').replace('<', ' -').split(), 'i8') for p in paths]; ptr = np.concatenate([[0], np.cumsum([len(x) for x in lp])]); val = np.concatenate(lp); W, own, start, pos = index([P[x] for x in names], nm); O = occ(ptr, val, W, own, start, pos, K)
    rec = np.zeros(len(paths), 'i8'); np.maximum.at(rec, pid, d['records'].to_numpy()); score = (d['read_end'] - d['read_start'] - 5 * d['edits']).to_numpy(); best = np.full(n, -10**6); np.maximum.at(best, rd, score); delta = best[rd] - score
    V = Vec(K); A = combine(rd, pid, delta < 5, n, V, O); B = combine(rd, pid, (delta >= 5) & (delta < 10), n, V, O); f = np.full(n, -1); w = np.flatnonzero(delta == 0)[::-1]; f[rd[w]] = w   # first line with the best score
    L = np.zeros(nm + 1, 'i8'); L[list(ln)] = list(ln.values()); mid = ((d['path_start'] + d['path_end']) // 2).to_numpy()[f]; cum = np.concatenate([[0], np.cumsum(L[np.abs(val)])]); b0 = cum[ptr[pid[f]]]; k = np.searchsorted(cum, b0 + mid, side='right') - 1; off = b0 + mid - cum[k]; sg = val[k]; off = np.where(sg > 0, off, L[np.abs(sg)] - 1 - off)
    return save(inp + alls, t, r, V.table(K), s[f], frag[f], d['mate'].to_numpy()[f], A, B, d['edits'].to_numpy()[f], (d['read_end'] - d['read_start']).to_numpy()[f], np.abs(sg), off, int((rec != O.sum(1)).sum()), len(paths), len(d), t0)
def one_syng(a):   # syngk = only the syncmers that impg uses (none that the panel also has outside of the region)
    inp, t, r = a; pairs = '.pairs' * inp.endswith('.pairs'); inp = inp.removesuffix('.pairs'); t0 = time.time(); z = np.load(f'{G}/feat/syng/{t}/{r}.npz'); K = len(z['names']); S = {str(s): i for i, s in enumerate(z['samples'])}; nd = z['isnode'] & (z['kept'] | (inp == 'syng')); key = np.array([int(k) for k in z['keys'][nd]]); M = z['M'][:, nd].T; at = pd.Series(np.arange(len(key)), key)
    d = rows(f'{G}/feat/reads/syng/{t}/{r}.tsv.gz', ['sample', 'read', 'mate', 'length', 'syncmers'], {'sample': 'category', 'read': str, 'syncmers': str, 'mate': 'u1'})
    if pairs:   # the file of the graph reads knows which reads have no mate in the FASTA
        g = rows(f'{G}/feat/reads/graph/{t}/{r}.tsv.gz', ['sample', 'read', 'mate'], {'sample': str, 'read': str, 'mate': 'u1'}); one = g[g['mate'] == 0]; d = d[~(d['sample'].astype(str) + ' ' + d['read']).isin(set(one['sample'] + ' ' + one['read']))].reset_index(drop=True) if (g['mate'] > 0).any() else d
    s = d['sample'].cat.categories.map(S).to_numpy()[d['sample'].cat.codes.to_numpy()]; frag = pd.factorize(pd.Series(s).astype(str) + ' ' + d['read'])[0]
    c = d['syncmers'].str.split(',').explode(); q = c.str.split(':', expand=True); i = c.index.to_numpy(); v = at.reindex(np.abs(q[0].astype('i8').to_numpy())).to_numpy(); ok = ~np.isnan(v); i, v = i[ok], v[ok].astype('i8'); x = q[1].astype('i8').to_numpy()[ok]
    o = np.lexsort((v, i)); i, v, x = i[o], v[o], x[o]; new = np.concatenate([[True], (i[1:] != i[:-1]) | (v[1:] != v[:-1])]); i, v = i[new], v[new]; cut = np.concatenate([[0], np.flatnonzero(np.diff(i)) + 1, [len(i)]]) if len(i) else np.array([0]); V = Vec(K); memo = {}; n = len(d); A = np.zeros(n, 'i4'); B = np.zeros(n, 'i4'); ns = np.zeros(n, 'i4'); nb_ = np.zeros(n, 'i4')
    for u in range(len(cut) - 1):
        g = v[cut[u]:cut[u + 1]]; k = g.tobytes(); m = memo.get(k)
        if m is None:
            h = M[g]; have = (h > 0).sum(0); top = have.max(); lo = np.where(h > 0, h, 65535).min(0); m = memo[k] = (V.ids(np.where(have == top, lo, 0)[None])[0], V.ids(np.where((have == top - 1) & (have > 0), lo, 0)[None])[0], len(g), top)
        A[i[cut[u]]], B[i[cut[u]]], ns[i[cut[u]]], nb_[i[cut[u]]] = m
    return save(inp + pairs, t, r, V.table(K), s, frag, d['mate'].to_numpy(), A, B, ns - nb_, ns, np.zeros(n, 'i4'), np.zeros(n, 'i4'), 0, len(memo), n, t0)   # e = syncmers of the read that the best sequence lacks, al = syncmers of the read
def save(inp, t, r, U, s, frag, mate, a, b, e, al, node, off, bad, np_, nl, t0):
    o = f'{D}/cache/reads/{inp}/{t}'; os.makedirs(o, exist_ok=True); f = f'{o}/{r}'
    np.savez_compressed(f + '.tmp.npz', U=U, s=s.astype('u1'), frag=frag.astype('i4'), mate=mate.astype('u1'), a=a, b=b, e=np.minimum(e, 65535).astype('u2'), al=al.astype('u2'), node=node.astype('i4'), off=off.astype('i4'), records_differ=bad); os.rename(f + '.tmp.npz', f + '.npz')
    return inp, t, r, U.shape[1], nl, len(s), np_, bad, len(U), int((a == 0).sum()), round(time.time() - t0, 1)
if __name__ == '__main__':
    inp, n, tests = sys.argv[1], int(sys.argv[2]), sys.argv[3:]; J = [(inp, t, r) for t in tests for r in ev.harness.regions(t) if not os.path.exists(f'{D}/cache/reads/{inp}/{t}/{r}.npz')]; J.sort(key=lambda a: (a[1] != 'cmrg-hprc', int(a[2].split('_')[1]) - int(a[2].split('_')[2]))); ev.log(f'start {inp} {tests}: {len(J)} regions, {n} processes')
    print('input', 'test', 'region', 'candidates', 'lines', 'reads', 'distinct_paths_or_syncmer_sets', 'of_these_records_not_the_copies', 'distinct_vectors', 'reads_that_fit_nothing', 'seconds', sep='\t', flush=True)
    with ProcessPoolExecutor(n) as ex:
        for x in ex.map(one_syng if inp.startswith('syng') else one_graph, J, chunksize=1): print(*x, sep='\t', flush=True)
    ev.log('end')
