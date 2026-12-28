# Wrong calls of the sum of logs on the tune regions: which input is for and which against the true pair
import sys, collections
from ev import *
D = load([r for r in REG if PART[r] == 'tune']); L = lambda c: -np.log(np.maximum(1 - c * c, 1e-9))
def lo(c): return np.where(np.isnan(c), np.nanmin(c, 1, keepdims=True), c)
g = sys.argv[1]
for t in TESTS:
    C = collections.Counter(); R = collections.Counter(); lost = collections.Counter(); sep = collections.defaultdict(list)
    for r, d in D.items():
        a, b = lo(cosines(d, g, t)), lo(cosines(d, 'syng', t)); la, lb = L(a), L(b); S = la + lb; p = pick(d, S); pa, pb = pick(d, a), pick(d, b)
        for q in np.flatnonzero(d['use']):
            H = d['H'][q]; best = H.max(); C['person-regions'] += 1; C['best in panel, haplotypes'] += int(best); C['called, haplotypes'] += int(H[p[q]]); C['best of the two, haplotypes'] += int(max(H[pa[q]], H[pb[q]]))
            if H[p[q]] == best: continue
            ok = np.flatnonzero(H == best); k = ok[S[q, ok].argmax()]; x, y = la[q, k] - la[q, p[q]], lb[q, k] - lb[q, p[q]]   # best right pair against the called pair
            s = lambda v: '+' if v > 1e-9 else '-' if v < -1e-9 else '='
            C[f'wrong: graph {s(x)} syng {s(y)}'] += 1; R[r] += int(best - H[p[q]]); C['wrong'] += 1; C['wrong, graph alone right'] += H[pa[q]] == best; C['wrong, syng alone right'] += H[pb[q]] == best; C['wrong, a right pair in the first 5'] += (S[q] > S[q, k]).sum() < 5
            sep['graph'].append(x); sep['syng'].append(y)
    print(t, dict(C)); print('   quantiles of the difference right - called: graph', np.round(np.quantile(sep['graph'], [.05, .25, .5, .75, .95]), 4), 'syng', np.round(np.quantile(sep['syng'], [.05, .25, .5, .75, .95]), 4)); print('   regions with a loss', len(R), R.most_common(25))
