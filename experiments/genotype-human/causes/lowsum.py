# SYNG: does a person with a wrong call have more unread (or doubled) syncmers of the true pair than the people with a right call in the same region?
# Rank of each wrong sample-region among the right ones of its region (0.5 = no difference), split by the near ratio (under half of the expected reads on what tells the true haplotypes apart, or not). lowsum.py
import collections, statistics as st
R = lambda f: {(x[0], x[1]): x for x in (l.rstrip('\n').split('\t') for l in open(f))}
for t in ('cmrg-hprc', 'cmrg-hgsvc'):
    L, N = R(f'low.SYNG.{t}.tsv'), R(f'near.SYNG.{t}.tsv'); skip = collections.Counter(); right = collections.defaultdict(list); bad = collections.defaultdict(list)
    for k, x in L.items():
        if len(x) < 10: skip[x[3], x[2]] += 1; continue
        if x[2] == 'False': right[k[0]].append(x); continue
        y = N.get(k); c = 'not in near' if y is None else 'no contrast' if len(y) < 8 or float(y[5]) <= 0 else 'near under half' if float(y[4]) / float(y[5]) < .5 else 'near over half'
        bad[c].append(x)
    print(t, 'rows', len(L), 'without counts', dict(skip))
    for c, v in bad.items():
        o = []
        for i, n in ((7, 'weight under half'), (8, 'weight over 1.5x'), (6, 'zero reads / syncmers'), (9, 'depth')):
            f = (lambda x: float(x[6]) / max(1, float(x[4]))) if i == 6 else (lambda x: float(x[i])); q = []; w = []
            for x in v:
                r = [f(y) for y in right[x[0]]]
                if len(r) < 5: continue
                a = f(x); q.append((sum(y < a for y in r) + .5 * sum(y == a for y in r)) / len(r)); w.append((a, st.median(r)))
            o.append(f'{n}: rank {st.mean(q):.3f} (top tenth {sum(z >= .9 for z in q) / len(q):.1%}), median {st.median(a for a, _ in w):.3f} against {st.median(b for _, b in w):.3f}')
        print('  ', c, len(v), 'compared', len(q), '|', ' | '.join(o))
    v = bad['near over half']; g = collections.Counter(x[0] for x in v); print('   near over half: regions with fewer than 5 right people', sum(n for r, n in g.items() if len(right[r]) < 5), 'of', len(v), [(r, n, len(right[r])) for r, n in g.most_common(12)])
