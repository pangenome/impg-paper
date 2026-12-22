# Borders of the approximate and of the edge-only TPA projection against the exact one, 400 HPRC regions (-d 10000 rows).
# Edge-only border = border of the exact 200 bp end queries (01-edge-queries.sh) nearest to the approximate border, at most 300 bp
# away, else the approximate border (alignment ends inside the region). Strand is ignored: -d merges both strands in one row.
# "reachable" = the exact border is one of the end-query borders or the approximate border. Usage: 02-compare.py > borders.tsv
import collections, sys
W = '/scratch/guarracino/tmp/impg-paper/hprc-index/'; O = W + 'tpaoff/'
def rd(p, strand):
    g = collections.defaultdict(list)
    for l in open(p):
        f = l.rstrip('\n').split('\t'); g[(f[0], f[5]) if strand else f[0]].append((int(f[1]), int(f[2])))
    return {k: sorted(v) for k, v in g.items()}
S = collections.defaultdict(list); skip = collections.Counter(); reach = collections.Counter()
for l in list(open(W + 'lists/regions.tsv'))[1:]:
    i, z = l.split('\t')[:2]; z = int(z)
    a, e = (rd(f'{O}out/after.{m}/{i}.bed', True) for m in ('approx', 'exact'))
    ends = [rd(f'{O}edge400/{i}.{s}.bed', False) for s in ('left', 'right')]
    for k in e:
        E = [r for g in ends for r in g.get(k[0], [])]; V = {v for r in E + a.get(k, []) for v in r}
        reach[z] += sum(v in V for r in e[k] for v in r); reach[z, 'n'] += 2 * len(e[k])
        for r in e[k]:
            for v in r:
                if v not in V: print('not reachable', i, k, r, v, file=sys.stderr)
        if len(a.get(k, [])) != len(e[k]): skip[z] += len(e[k]); continue
        for p, r in zip(a[k], e[k]):
            for j in (0, 1):
                c = [q[j] for q in E if abs(q[j] - p[j]) <= 300]
                b = min(c, key=lambda v: abs(v - p[j])) if c else p[j]
                S[z].append((abs(p[j] - r[j]), abs(b - r[j])))
print('region_bp', 'mode', 'borders', 'same_as_exact', 'median_bp', 'p99_bp', 'max_bp', 'over_10bp', 'exact_rows_not_paired', 'reachable', 'all_exact_borders', sep='\t')
for z in sorted(S):
    for m, n in ((0, 'approximate'), (1, 'edge-only')):
        v = sorted(t[m] for t in S[z]); c = len(v)
        print(z, n, c, v.count(0), v[c // 2], v[int(.99 * c)], v[-1], sum(t > 10 for t in v), skip[z], reach[z], reach[z, 'n'], sep='\t')
