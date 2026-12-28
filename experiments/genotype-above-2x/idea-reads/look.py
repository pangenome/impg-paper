"""First look at the read lines of the graph path: mates, clips, edits, places. Tune regions only."""
import sys, numpy as np, pandas as pd, collections
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
t = 'cmrg-hprc'; P = h.part(t); R = [r for r in h.regions(t) if P[r] == 'tune']; R = sorted(R, key=lambda r: int(r.split('_')[2]) - int(r.split('_')[1]))
for r in (R[5], R[40], R[80]):
    d = pd.read_csv(f'{h.G}/feat/reads/graph/{t}/{r}.tsv.gz', sep='\t', dtype={'sample': 'category', 'read': str, 'path': str}); d = d[d['sample'] == 'HG00438']
    g = d.groupby(['read', 'mate']); n = g.size(); k = d.groupby('read').mate.nunique(); u = d.read_length - d.read_end + d.read_start; best = g.edits.min()
    print(r, int(r.split('_')[2]) - int(r.split('_')[1]), 'lines', len(d), 'reads', len(n), 'fragments', len(k), 'with both mates', int((k == 2).sum()), 'read length', collections.Counter(d.read_length).most_common(3))
    print('  lines per read', n.describe()[['mean', '50%', 'max']].tolist(), 'records per line', d.records.describe()[['mean', '50%', 'max']].tolist())
    print('  clipped lines', float((u > 0).mean()), 'clip quantiles', np.percentile(u[u > 0], [10, 50, 90]).tolist() if (u > 0).any() else None, 'best edits per read', collections.Counter(best).most_common(8))
    gap = ((d.path_end - d.path_start) - (d.read_end - d.read_start)); print('  lines with a net gap', float((gap != 0).mean()), 'sizes', collections.Counter(gap[gap != 0]).most_common(6))
