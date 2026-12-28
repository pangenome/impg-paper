"""Distance between the mates: fragments with one line per mate, all records on opposite strands of one path, distance on a candidate. Tune regions, 38 people."""
import sys, re, numpy as np, pandas as pd, collections
sys.path[:0] = ['/moosefs/guarracino/impg-paper/genotype-above-2x/scripts', '/moosefs/guarracino/impg-paper/genotype-above-2x/feat/graph-run/scripts']; import harness as h, features as f
t = 'cmrg-hprc'; P = h.part(t); R = [r for r in h.regions(t) if P[r] == 'tune']; R = sorted(R, key=lambda r: int(r.split('_')[2]) - int(r.split('_')[1])); D = collections.defaultdict(list)
for r in R[20:60:4]:
    ln, W = f.graph(f'{f.GRAPH["cmrg-hprc"]}/impgd/{r}/g.gfa'); n0 = next(n for n in W if n.startswith('grch38')); w = W[n0]; off = np.concatenate([[0], np.cumsum([ln[abs(x)] for x in w])]); at = collections.defaultdict(list)
    for i, x in enumerate(w): at[abs(x)].append(i)
    d = pd.read_csv(f'{h.G}/feat/reads/graph/{t}/{r}.tsv.gz', sep='\t', dtype={'sample': str, 'read': str, 'path': str})
    d = d[(d.read_start == 0) & (d.read_end == d.read_length)]; d = d.drop_duplicates(['sample', 'read', 'mate'], keep=False)
    def place(p, a, b):
        x = [int(v) * (1 if s == '>' else -1) for s, v in re.findall('([<>])([0-9]+)', p)]; c = at.get(abs(x[0]), ())
        if len(c) != 1: return None
        i = c[0]
        if w[i] == x[0]: return (1, off[i] + a, off[i] + b) if w[i:i + len(x)] == x else None
        return (-1, off[i + 1] - b, off[i + 1] - a) if [-v for v in w[max(i - len(x) + 1, 0):i + 1]][::-1] == x else None
    d['pl'] = [place(*v) for v in zip(d.path, d.path_start, d.path_end)]; d = d[d.pl.notna()]
    for (s, q), g in d.groupby(['sample', 'read']):
        if len(g) == 2:
            a, b = g.pl; D[s].append((b[2] - a[1]) if a[0] == 1 and b[0] == -1 else (a[2] - b[1]) if a[0] == -1 and b[0] == 1 else -9999)
for s in sorted(D): v = np.array(D[s]); u = v[v > -9999]; print(s, len(v), 'same strand', int((v == -9999).sum()), 'quantiles 0.1 1 5 25 50 75 95 99 99.9', np.percentile(u, [.1, 1, 5, 25, 50, 75, 95, 99, 99.9]).round().astype(int).tolist(), 'below 0', int((u <= 0).sum()))
