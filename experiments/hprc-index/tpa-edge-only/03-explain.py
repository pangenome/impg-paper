# Each border where the edge-only simulation differs from exact: which border did 02-compare.py take, and was the exact one available?
import collections
src = open('02-compare.py').read().split("S = collections")[0]; exec(src)
n = collections.Counter(); other = []
for l in list(open(W + 'lists/regions.tsv'))[1:]:
    i = l.split('\t')[0]
    a, e = (rd(f'{O}out/after.{m}/{i}.bed', True) for m in ('approx', 'exact'))
    ends = [rd(f'{O}edge400/{i}.{s}.bed', False) for s in ('left', 'right')]
    for k in e:
        if len(a.get(k, [])) != len(e[k]): continue
        E = [r for g in ends for r in g.get(k[0], [])]; V = {v for r in E for v in r}
        for p, r in zip(a[k], e[k]):
            for j in (0, 1):
                c = [q[j] for q in E if abs(q[j] - p[j]) <= 300]
                b = min(c, key=lambda v: abs(v - p[j])) if c else p[j]
                if b == r[j]: continue
                w = ('took another end-query border, ' if c else 'took the approximate border, ') + ('exact one is an end-query border' if r[j] in V else 'exact one is the approximate border' if r[j] == p[j] else 'exact one missing')
                n[w] += 1
                if 'missing' in w or not c: other.append((i, k, 'exact', r, 'approx', p, 'taken', b))
print(sum(n.values())); print(*n.items(), sep='\n'); print(*other[:15], sep='\n')
